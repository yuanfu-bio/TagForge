"""PI-seq read evidence, directional ties and post-rmMP accounting."""
from dataclasses import replace
from unittest import TestCase

import pyarrow.parquet as pq

import test_paired_umi as paired
from test_paired_umi import CLEAN, CONFIG, EXT, FB10, FB12, U1, U2, pair
from tagforge.checkpoint import _stage_settings
from tagforge.columnar import open_records
from tagforge.config import ConfigError
from tagforge.pipeline import run_pipeline, run_step
from tagforge.quick_test import quick_test_sample
from tagforge.umi_confidence import _rank, OUTPUTS

ALT = "T" + CLEAN[1:]
BRIDGE = "TA" + CLEAN[2:]
LEFT = U1 + U2
RIGHT = "T" + LEFT[1:]


class ConfidenceTests(TestCase):
    setUp = paired.PairedTests.setUp
    inputs = paired.PairedTests.inputs

    def config(self, mode="apply", layout=CONFIG, extra="", **kwargs):
        layout = layout.replace("umi:\n", f"umi:\n  confidence:\n    mode: {mode}\n{extra}")
        return paired.PairedTests.config(self, layout=layout, **kwargs)

    def process(self, cfg):
        for stage in ("extract", "correct", "dedup"):
            run_step(cfg, "example", stage)
        d = cfg.output_dir / "example/03_molecules"
        assigned, final = (pq.read_table(d / f"example.{s}").to_pylist() for s in OUTPUTS[:2])
        old = list(open_records(d / "example.molecule_detail.rmMP.parquet"))
        self.assertEqual(len(final), len(old))
        self.assertEqual(sum(m["reads_count"] for m in final),
                         sum(m["reads_count"] for m in assigned if m["retained"]))
        for r in old:
            self.assertEqual(set(r), {"PB", "FB_name", "corrected_umi", "reads_count", "raw_umi_count"})
        return assigned, final

    def test_all_backends_repeated_ids_and_both_lengths(self):
        self.inputs([pair(CLEAN, anchor=""), pair(ALT), pair(U1 + FB10 + U2 + EXT)])
        for backend in ("duckdb", "external_sort", "sqlite"):
            with self.subTest(backend=backend):
                cfg = self.config()
                cfg.output_dir = self.root / backend
                cfg.umi_aggregation_backend = backend
                cfg.umi_workers = 2
                cfg.umi_batch_size = 1
                assignments, final = self.process(cfg)
                self.assertEqual(len(assignments), 3)
                self.assertEqual(len(final), 2)
                first, other = sorted(final, key=lambda x: x["FB_name"])
                self.assertEqual(first["directional_umi"], LEFT)
                self.assertEqual(first["corrected_umi"], RIGHT)
                self.assertTrue(first["representative_changed"])
                self.assertEqual(first["selection_reason"], "paired_agreement")
                self.assertEqual(first["confidence_grade"], "B")
                self.assertEqual(first["reads_count"], 2)
                self.assertEqual(other["confidence_grade"], "B")

    def test_audit_reuse_apply_resume_retire(self):
        self.inputs([pair(CLEAN, low=[0], q1={0: 20}), pair(ALT)])
        audit = self.config("audit")
        assignments, final = self.process(audit)
        self.assertEqual(final[0]["corrected_umi"], LEFT)
        self.assertEqual(final[0]["preferred_umi"], RIGHT)
        self.assertEqual({r["variable_sites"] for r in assignments}, {"0"})
        self.assertEqual({r["site_votes"] for r in assignments}, {0, 1})
        apply = self.config()
        self.assertEqual(_stage_settings(audit, "correct"), _stage_settings(apply, "correct"))
        self.assertNotEqual(_stage_settings(audit, "dedup"), _stage_settings(apply, "dedup"))
        self.assertEqual(run_step(apply, "example", "correct")[1], "skipped")
        results, final = self.process(apply)
        self.assertEqual(final[0]["corrected_umi"], RIGHT)
        self.assertEqual(final[0]["selection_reason"], "site_quality")
        self.assertEqual(run_step(apply,"example","dedup")[1], "skipped")
        run_pipeline(apply, ["example"])
        base = apply.output_dir / "example"
        self.assertIn("Molecule confidence", (base / "06_report/example.report.html").read_text())
        run_pipeline(self.config("off"), ["example"])
        self.assertFalse(any((base / "03_molecules" / f"example.{s}").exists() for s in OUTPUTS))

    def test_one_high_quality_end_is_sufficient_when_calls_agree(self):
        self.inputs([pair(CLEAN, low=[0]),pair(ALT)])
        assignments, final=self.process(self.config())
        self.assertTrue(final[0]["representative_ambiguous"])
        self.assertFalse(final[0]["possible_pcr_variant"])
        self.assertEqual(final[0]["corrected_umi"], LEFT)
        self.assertEqual([a["site_votes"] for a in assignments], [1,1])

    def test_equal_high_support_is_still_one_uncertain_molecule(self):
        self.inputs([pair(ALT), pair(CLEAN)])
        _, final = self.process(self.config())
        self.assertEqual(len(final), 1)
        r = final[0]
        self.assertEqual(r["corrected_umi"], LEFT)
        self.assertEqual((r["sequence_grade"], r["confidence_grade"]), ("B", "D"))
        self.assertTrue(r["representative_ambiguous"] and r["possible_pcr_variant"])
        self.assertEqual((r["paired_agree_reads"], r["rep_agree_reads"]), (2, 1))

    def test_abundance_two_to_one_and_two_to_two(self):
        for n in [1,2]:
            self.inputs([pair(CLEAN, anchor="")]*2 + [pair(ALT)]*n)
            cfg=self.config()
            cfg.output_dir = self.root / str(n)
            _, final = self.process(cfg)
            self.assertEqual(len(final), n)
            self.assertEqual(final[0]["corrected_umi"], LEFT)
            self.assertEqual(final[0]["confidence_grade"], "C")
            self.assertFalse(final[0]["representative_changed"])

    def test_chain_keeps_membership_and_exposes_distance(self):
        self.inputs([pair(CLEAN)]*3+[pair(ALT)]*2+[pair(BRIDGE)])
        assignments, final = self.process(self.config())
        self.assertEqual(len(final), 1)
        self.assertEqual(final[0]["max_directional_distance"], 2)
        self.assertTrue(final[0]["transitive_merge"])
        self.assertEqual(final[0]["max_directional_hops"], 2)
        end = next(a for a in assignments if a["directional_hops"] == 2)
        self.assertEqual(end["directional_parent"], RIGHT)
        self.assertEqual((final[0]["sequence_grade"], final[0]["confidence_grade"]), ("A","C"))
        self.assertEqual(sorted(r["directional_distance"] for r in assignments), [0,1,2])

    def test_indel_recovery_and_correction_do_not_add_direct_votes(self):
        self.inputs([pair(CLEAN)]*3+[pair("T"+CLEAN[1:],CLEAN,[0]), pair(U1 + FB12 + U2[1:] + EXT)])
        for recover in (False, True):
            cfg = self.config(artifact="conservative", layout=CONFIG.replace(paired.LINK, paired.LINK +
                ("\n      linker_policy: reject_conflicts" if recover else "")))
            cfg.output_dir=self.root / str(recover)
            cfg.artifact_merge=replace(cfg.artifact_merge,recover_filtered=recover)
            assignment, final=self.process(cfg)
            self.assertEqual(len(final), 1)
            r=final[0]
            self.assertEqual((r["reads_count"],r["raw_umi_count"],r["rep_agree_reads"]),(5,2,3))
            self.assertTrue(r["paired_corrected"] and r["indel_merged"])
            self.assertEqual(r["confidence_grade"],"A")
            self.assertIn("recover" if recover else "merge",[a["assignment"] for a in assignment])
            self.assertEqual(quick_test_sample(cfg,"example",5)["molecules"],1)

    def test_rmmp_tie_removed_and_empty_output(self):
        self.inputs([pair(CLEAN),replace(pair(CLEAN),r1_seq="AAAA"+pair(CLEAN).r1_seq[4:])])
        assignments, final=self.process(self.config())
        self.assertEqual(final, [])
        self.assertEqual(len(assignments), 2)
        self.assertFalse(any(a["retained"] for a in assignments))

    def test_configuration_and_determinism(self):
        for options in (dict(consensus="off"),dict(mode="on"),dict(extra="    high_q: 100\n"),
                        dict(extra="    wrong: value\n")):
            with self.assertRaises(ConfigError):
                self.config(**options)
        xs = [(LEFT,"unconfirmed","normal",""), (RIGHT,"agree","normal","1"*16)]
        self.assertEqual(_rank(LEFT,xs,"apply"),_rank(LEFT,reversed(xs),"apply"))

    def test_no_valid_umi_keeps_typed_empty_outputs(self):
        self.inputs([pair("N" + CLEAN[1:])])
        assigned, final = self.process(self.config())
        self.assertEqual((assigned, final), ([], []))

    def test_singleton_conflict_and_unconfirmed_are_distinct(self):
        self.inputs([pair(CLEAN, ALT), pair(U1 + FB10 + U2 + EXT, anchor="")])
        _, final = self.process(self.config())
        self.assertEqual({r["FB_name"]: r["confidence_grade"] for r in final},
                         {"long": "D", "short": "C"})

    def test_chain_reselection_preserves_original_path(self):
        self.inputs([pair(CLEAN, anchor=""), pair(ALT, anchor=""), pair(BRIDGE)])
        assignments, final = self.process(self.config())
        r = final[0]
        self.assertEqual(r["corrected_umi"], BRIDGE[:8] + U2)
        self.assertEqual(r["directional_umi"], LEFT)
        self.assertEqual((r["sequence_grade"], r["confidence_grade"]), ("B", "C"))
        self.assertEqual(next(a for a in assignments if a["assignment"] == "representative")["directional_hops"], 2)
