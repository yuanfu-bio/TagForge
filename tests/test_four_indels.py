"""End-to-end controls for 1 bp UMI indels, including truncated left observations."""
from dataclasses import replace
import unittest

import pyarrow.parquet as pq

import test_paired_umi as paired
import test_umi_artifacts as artifacts
from test_paired_umi import CONFIG, U1, U2, EXT, FB10, FB12, CLEAN, pair
from tagforge.config import ConfigError, load_config
from tagforge.quick_test import quick_test_sample


def events(fb):
    return [U1[:4] + "T" + U1[4:] + fb + U2 + EXT, U1[:-1] + fb + U2 + EXT,
            U1 + fb + "C" + U2 + EXT, U1 + fb + U2[1:] + EXT]


class FourIndelTests(unittest.TestCase):
    setUp = paired.PairedTests.setUp
    inputs = paired.PairedTests.inputs
    process = artifacts.ArtifactTests.process

    def config(self, mode="conservative", confidence=True, consensus="correct"):
        mode_conf = "apply" if confidence else "off"
        layout = CONFIG.replace("umi:\n", f"umi:\n  confidence:\n    mode: {mode_conf}\n")
        return paired.PairedTests.config(self, consensus=consensus, artifact=mode, layout=layout)

    def test_mixed_fb_four_singletons_share_one_snapshot(self):
        self.inputs([pair(r) for fb in (FB10, FB12) for r in [U1 + fb + U2 + EXT, *events(fb)]])
        for backend in ("duckdb", "sqlite", "external_sort"):
            with self.subTest(backend=backend):
                cfg = self.config()
                self.assertEqual(cfg.artifact_merge.min_parent_reads, 1)
                cfg.umi_aggregation_backend = backend
                cfg.output_dir = self.root / backend
                cfg.barcode_workers = 2
                stats, rows, mols = self.process(cfg)
                self.assertEqual(stats["one_to_one_candidates"], 8)
                self.assertEqual(stats["eligible_by_type"], dict.fromkeys(
                    ["umi1_insertion", "umi1_deletion", "umi2_insertion", "umi2_deletion"], 2))
                self.assertEqual((stats["merged"], stats["recovered_reads"]), (6, 2))
                self.assertEqual(len({r["source_row"] for r in rows}), 8)
                self.assertEqual({r["child_pair_support"] for r in rows}, {"confirmed"})
                self.assertEqual({r["child_umi"] for r in rows if r["decision"] == "recover"}, {U1[:-1] + U2})
                self.assertEqual(len(mols), 2)
                for m in mols:
                    self.assertEqual((m["corrected_umi"], int(m["reads_count"]), int(m["raw_umi_count"])),
                                     (U1 + U2, 5, 5))
                root = cfg.output_dir / "example/03_molecules"
                scores = pq.read_table(root / "example.molecule_confidence.parquet").to_pylist()
                self.assertEqual(len(scores), 2)
                for m in scores:
                    self.assertEqual((m["confidence_grade"], m["rep_agree_reads"], m["recovered_reads"]),
                                     ("B", 1, 1))
                mapped = pq.read_table(root / "example.umi_assignment.parquet").to_pylist()
                self.assertEqual([r["raw_umi"] for r in mapped if r["indel_type"] == "umi1_deletion"], [U1[:-1] + U2]*2)
                self.assertEqual(quick_test_sample(cfg, "example", 10)["artifact_merge"], stats)

    def test_audit_and_explicit_thresholds(self):
        cfg = self.config("audit", consensus="audit")
        left = events(FB12)[1]
        self.inputs([pair(CLEAN), pair(left), pair(events(FB12)[-1])])
        stats, rows, molecules = self.process(cfg)
        self.assertEqual((stats["candidates"], stats["reads_after"], len(molecules)), (2, 2, 2))
        self.assertTrue(all(r["applied"] == "no" for r in rows))
        for threshold, eligible in [(3, 0), (2, 0), (1, 2)]:
            with self.subTest(threshold=threshold):
                base = self.config(confidence=False)
                path = base.path
                path.write_text(path.read_text().replace("mode: conservative",
                                f"mode: conservative\n    min_parent_reads: {threshold}"))
                base.artifact_merge = load_config(path).artifact_merge
                stats, _, _ = self.process(base)
                self.assertEqual(stats["candidates"], eligible)
        text = path.read_text()
        for option in ("min_parent_reads: 0", "max_indel: 2", "max_child_reads: 2"):
            path.write_text(text.replace("min_parent_reads: 1", option))
            with self.subTest(option=option), self.assertRaises(ConfigError):
                load_config(path)

    def test_every_umi1_deletion_position_including_first_and_last(self):
        short = [U1[:i] + U1[i+1:] for i in range(len(U1))]
        self.inputs([pair(CLEAN)] + [pair(prefix + FB12 + U2 + EXT) for prefix in short])
        stats, rows, mols = self.process(self.config())
        self.assertEqual({r["observed"] for r in rows}, set(short))
        self.assertEqual((stats["recovered_reads"], stats["one_to_one_candidates"]), (8, 8))
        self.assertEqual((len(mols), int(mols[0]["reads_count"])), (1, 9))

    def test_guarded_assignments(self):
        left = events(FB12)[1]
        child = pair(left)
        a = pair(CLEAN)
        def other_pb(r):
            return replace(r, r1_seq="CCCC" + r.r1_seq[4:])
        for reads, reason in [
                ([child], "no_parent"),
                ([a, child, child], "not_singleton"),
                ([a, child, other_pb(child)], "multi_pb"),
                ([a, child, other_pb(a)], "multi_pb"),
                ([a, pair("G" + left), child], "multiple_parents"),
                ([a, pair(left, CLEAN)], "child_unconfirmed"),
                ([a]*3 + [pair(left, anchor="")], "child_unconfirmed"),
                ([a, pair(events(FB12)[-1], anchor="")], "child_unconfirmed"),
                ([pair(CLEAN, low=(0,), q1={0: 19}), child], "weak_parent_evidence"),
                ([pair(CLEAN, anchor=""), child], "weak_parent_evidence"),
                ([a, pair(CLEAN, "T"+CLEAN[1:]), child], "weak_parent_evidence"),
                ([a, pair("T" + CLEAN[1:]), child], "weak_parent_evidence"),
                ([pair("T" + CLEAN[1:], CLEAN, [0]), child], "insufficient_clean_reads")]:
            with self.subTest(reason=reason, n=len(reads)):
                self.inputs(reads)
                cfg = self.config()
                stats, rows, _ = self.process(cfg)
                self.assertEqual(stats["candidates"], 0)
                self.assertIn(reason, {r["decision"] for r in rows})
                self.assertEqual(quick_test_sample(cfg, "example", len(reads))["artifact_merge"], stats)

    def test_only_one_base_and_one_side_can_change(self):
        self.inputs([pair(CLEAN), pair(U1[:-2] + FB12 + U2 + EXT),
                     pair(U1[:-1] + FB12 + U2[1:] + EXT),
                     pair(U1 + FB12 + U2[2:] + EXT),
                     pair(U1[:-1] + FB12 + "A" + U2[1:] + EXT),
                     pair(U1[:-2] + "N" + FB12 + U2 + EXT)])
        stats, rows, _ = self.process(self.config())
        self.assertEqual(stats["candidates"], 0)
        self.assertEqual([r["decision"] for r in rows], ["no_parent"])

    def test_homopolymer_gives_only_one_distinct_parent(self):
        full = "A"*8 + FB12 + U2 + EXT
        self.inputs([pair(full), pair(full[1:]), pair(U1 + FB12 + U2[1:] + EXT)])
        cfg = self.config()
        stats, rows, _ = self.process(cfg)
        self.assertEqual(stats["recovered_reads"], 1)
        self.assertEqual({r["decision"] for r in rows}, {"recover", "no_parent"})
