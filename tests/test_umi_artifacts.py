"""Known sequence/structure controls for residual PI-seq UMI indels."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from test_mixed_layout import CONFIG, U1, U2, LINK
from tagforge.barcode_correct import _correct_part
from tagforge.checkpoint import _stage_settings
from tagforge.columnar import open_records
from tagforge.config import load_config, ConfigError
from tagforge.external_tools import ExternalToolVersions
from tagforge.io_utils import open_tsv
from tagforge.pipeline import run_pipeline, run_step
from tagforge.quick_test import quick_test_sample

FB = "TGAACGTCAACC"
SHORT = "AGCTCGGTTC"
PB = "TTTT"
NORMAL = U1 + FB + U2 + LINK
DEL = U1 + FB + U2[1:] + LINK
INS = U1 + FB + "C" + U2 + LINK
LEFT = U1[:4] + "T" + U1[4:] + FB + U2 + LINK
VERSIONS = ExternalToolVersions("test", "test")


class ArtifactTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root / "full.tsv").write_text(f"A\t{FB}\nB\t{SHORT}\n")
        (self.root / "panel.tsv").write_text("FB_ID\tantibody_name\nA\tlong\nB\tshort\n")
        for target in ("tagforge.pipeline.check_external_tools", "tagforge.quick_test.check_external_tools"):
            p = patch(target, return_value=VERSIONS)
            p.start()
            self.addCleanup(p.stop)
        self.inputs([NORMAL] * 3 + [DEL])

    def inputs(self, seqs):
        rows = [s if isinstance(s, tuple) else (PB, s) for s in seqs]
        for k in range(2):
            (self.root / f"r{k+1}.fq").write_text("".join(
                f"@dup/{k+1}\n{r[k]}\n+\n{'I' * len(r[k])}\n" for r in rows))

    def config(self, mode="conservative", policy="report", recover=False, extra=""):
        text = CONFIG.replace("umi:\n", f"umi:\n  artifact_merge:\n    mode: {mode}\n"
                              f"    recover_filtered: {str(recover).lower()}\n{extra}")
        text = text.replace(LINK, LINK + "\n      linker_policy: " + policy)
        # Isolate the original three-event rules with no paired consensus.
        text += "library:\n  type: PI-seq\npi_seq:\n  optimized: false\n"
        path = self.root / "config.yaml"
        path.write_text(text)
        cfg = load_config(path)
        cfg.chunk_size = 2
        cfg.umi_batch_size = 1
        cfg.trace_enabled = False
        cfg.downsample_enabled = False
        cfg.umi_duckdb_memory_mb = 512
        return cfg

    def process(self, cfg):
        for stage in ("extract", "correct", "dedup"):
            run_step(cfg, "example", stage)
        detail = cfg.output_dir / "example/03_molecules"
        stats = json.loads((detail / "example.umi_artifacts.json").read_text())
        decisions = list(open_tsv(detail / "example.umi_artifacts.tsv.gz"))
        mols = list(open_records(detail / "example.molecule_detail.parquet"))
        self.assertEqual(len(mols), stats["molecules_after"])
        self.assertEqual(sum(int(m["reads_count"]) for m in mols), stats["reads_after"])
        self.assertEqual(sum(int(m["raw_umi_count"]) for m in mols), stats["raw_umis_after"])
        return stats, decisions, mols

    def test_single_indels_cross_components_duplicate_read_ids_and_backends(self):
        for backend in ("duckdb", "external_sort", "sqlite"):
            with self.subTest(backend=backend):
                self.inputs([NORMAL] * 3 + [DEL, INS, LEFT])
                cfg = self.config()
                cfg.output_dir = self.root / backend
                cfg.umi_aggregation_backend = backend
                cfg.barcode_workers = 2
                stats, decisions, mols = self.process(cfg)
                self.assertEqual(stats["merged"], 3)
                self.assertEqual([m["corrected_umi"] for m in mols], [U1 + U2])
                self.assertEqual(int(mols[0]["reads_count"]), 6)
                self.assertEqual(int(mols[0]["raw_umi_count"]), 4)
                self.assertEqual(len({d["source_row"] for d in decisions}), 3)
                self.assertEqual({d["applied"] for d in decisions}, {"yes"})
                quick = quick_test_sample(cfg, "example", 6)
                self.assertEqual(quick["artifact_merge"], stats)
                self.assertEqual(quick["molecules"], 1)

    def test_off_audit_apply_reuse_and_retire(self):
        cfg = self.config("off")
        run_pipeline(cfg, ["example"])
        root = cfg.output_dir / "example"
        def tables():
            return [list(open_records(root / "03_molecules" / f"example.molecule_detail{suffix}.parquet"))
                    for suffix in ("", ".rmMP")]
        baseline = tables()
        audit = self.config("audit")
        stats, decisions, _ = self.process(audit)
        self.assertEqual((stats["candidates"],stats["merged"]), (1,0))
        self.assertEqual(tables(), baseline)
        self.assertEqual(decisions[0]["applied"], "no")
        apply = self.config()
        self.assertEqual(_stage_settings(audit, "correct"), _stage_settings(apply, "correct"))
        self.assertNotEqual(_stage_settings(audit, "dedup"), _stage_settings(apply, "dedup"))
        self.assertEqual(run_step(apply, "example", "correct")[1], "skipped")
        run_pipeline(apply, ["example"])
        self.assertEqual([len(t) for t in tables()], [1, 1])
        self.assertIn("UMI artifact review", (root/"06_report/example.report.html").read_text())
        self.assertEqual(run_step(apply, "example", "dedup")[1], "skipped")
        run_pipeline(cfg, ["example"])
        self.assertEqual(tables(), baseline)
        self.assertFalse((root/"02_corrected/example.umi_evidence.parquet").exists())
        self.assertFalse((root/"03_molecules/example.umi_artifacts.json").exists())

    def test_excluded_read_recovery_requires_explicit_opt_in(self):
        for mode, recover, after in (("audit",True,3),("conservative",False,3),("conservative",True,4)):
            cfg = self.config(mode, "reject_conflicts", recover)
            stats, decisions, mols = self.process(cfg)
            self.assertEqual((stats["reads_before"],stats["reads_after"]), (3,after))
            self.assertEqual(stats["merged"], 0)
            self.assertEqual(stats["recovered_reads"], after-3)
            self.assertEqual(len(mols),1)
            self.assertEqual(decisions[0]["decision"], "recover" if recover else "filtered_held")

    def test_real_molecules_conflicts_and_multiple_parents(self):
        alternate = U1 + FB + U2[1:4] + "C" + U2[4:] + LINK
        for additions, reason in [
                ([(PB,DEL)]*2, "not_singleton"),
                ([DEL, ("CCCC",NORMAL)], "multi_pb"),
                ([DEL, ("CCCC",DEL)], "multi_pb"),
                ([DEL] + [alternate]*3, "multiple_parents"),
                ([U1+FB+"CCCCCCC"+LINK], "no_parent"),
                ([U1+FB+U2[:-1]+LINK], "already_clustered")]:
            with self.subTest(reason=reason):
                self.inputs([NORMAL]*3 + additions)
                stats, decisions, _ = self.process(self.config())
                self.assertEqual(stats["merged"],0)
                self.assertEqual(next(d for d in decisions if d["pb"] == PB)["decision"], reason)

    def test_clean_support_not_total_and_no_evidence_no_merge(self):
        self.inputs([NORMAL]*2 + [NORMAL[:-1]+"A", DEL, U1+FB+"CATTGAGC"+LINK,
                                   U1+FB+"CACTTAGC"+LINK, U1+SHORT+U2+LINK])
        stats, decisions, _ = self.process(self.config())
        self.assertEqual(len(decisions),1)
        self.assertEqual(decisions[0]["decision"], "insufficient_clean_reads")
        self.assertEqual(int(decisions[0]["clean_parent_reads"]), 2)
        self.assertEqual(stats["merged"],0)

    def test_parameters_cannot_relax_first_version_guards(self):
        for setting in ("min_parent_reads: 2", "max_indel: 2", "exclude_multi_pb: false",
                        "require_boundary_evidence: false", "max_child_reads: 2", "typo: 0"):
            with self.subTest(setting=setting), self.assertRaises(ConfigError):
                self.config(extra="    "+setting+"\n")
        with self.assertRaises(ConfigError):
            self.config("unexpected")

    def test_no_action_with_uncertain_endpoints_or_when_no_reads_pass(self):
        self.inputs([NORMAL] * 3 + [U1 + FB + "C" + U2[:-1] + "N" + LINK,
                                   U1 + FB + U2[1:] + "TACTTTTCAA", "N" + NORMAL,
                                   U1 + "A" + FB[1:] + U2[1:] + LINK])
        stats, _, _ = self.process(self.config())
        self.assertEqual(stats["events"], 0)
        self.inputs([U1[1:] + FB + U2 + LINK])
        stats, decisions, mols = self.process(self.config())
        self.assertEqual((stats["reads_before"], stats["merged"], decisions, mols), (0, 0, [], []))

    def test_interrupted_worker_does_not_duplicate_evidence(self):
        cfg = self.config()
        cfg.barcode_workers = 1
        run_step(cfg, "example", "extract")

        def interrupt_after_write(task, *args):
            result = _correct_part(task, *args)
            if task[0] == 1:
                raise RuntimeError("uncommitted second fragment")
            return result

        with patch("tagforge.barcode_correct._correct_part", side_effect=interrupt_after_write):
            with self.assertRaisesRegex(RuntimeError, "uncommitted"):
                run_step(cfg, "example", "correct")
        stats, decisions, mols = self.process(cfg)
        self.assertEqual((stats["merged"], len(decisions), len(mols)), (1, 1, 1))
        self.assertEqual(decisions[0]["source_row"], "1/2")
        self.assertEqual(int(mols[0]["reads_count"]), 4)
