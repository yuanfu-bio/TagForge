"""Paired UMIs, independent insert evidence and interactions with the residual indel pass."""
import json
from dataclasses import replace
import unittest
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from test_mixed_layout import CONFIG, U1, U2, LINK
from tagforge.barcode_correct import _build_correctors, evaluate_extracted_read, load_fb_annotation
from tagforge.checkpoint import _stage_settings
from tagforge.columnar import open_records
from tagforge.config import ConfigError, load_config
from tagforge.external_tools import ExternalToolVersions
from tagforge.extract import _extract_record
from tagforge.fastq import PairedRead
from tagforge.io_utils import open_tsv
from tagforge.paired_umi import extraction_windows
from tagforge.pipeline import run_pipeline, run_step
from tagforge.quick_test import quick_test_sample


FB10, FB12 = "CGTACGAAGT", "TGAACGTCAACC"
ANCHOR = "GAGAATTCCA"
EXT = LINK + "ATATAAGAAA"
SHORT = U1 + FB10[:5] + EXT + "TTGAGTAAGG"
CLEAN = U1 + FB12 + U2 + EXT
ERROR = "T" + CLEAN[1:21] + "C" + CLEAN[22:]


def pair(r2, mate=None, low=(), q1=None, anchor=ANCHOR):
    mate = r2 if mate is None else mate
    r1 = "TTTT" + (anchor + mate).translate(str.maketrans("ACGT", "TGCA"))[::-1]
    q = [40] * len(r2)
    for i in low:
        q[i] = 19
    qs = [40] * len(mate)
    for i, value in (q1 or {}).items():
        qs[i] = value
    return PairedRead("same", r1, "IIII" + "".join(chr(i + 33) for i in reversed(qs)) + "I" * len(anchor),
                      r2, "".join(chr(i + 33) for i in q))


class PairedTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root / "full.tsv").write_text(f"A\t{FB12}\nB\t{FB10}\n")
        (self.root / "panel.tsv").write_text("FB_ID\tantibody_name\nA\tlong\nB\tshort\n")
        self.inputs([pair(CLEAN)])
        for name in ("tagforge.pipeline.check_external_tools", "tagforge.quick_test.check_external_tools"):
            mock = patch(name, return_value=ExternalToolVersions("stub", "stub"))
            mock.start()
            self.addCleanup(mock.stop)

    def inputs(self, reads):
        for k in (1, 2):
            text = "".join(f"@same/{k}\n{getattr(r, f'r{k}_seq')}\n+\n{getattr(r, f'r{k}_qual')}\n"
                           for r in reads)
            (self.root / f"r{k}.fq").write_text(text)

    def config(self, consensus="correct", structure="filter", extra="", artifact="off", layout=CONFIG):
        opts = (f"  paired_umi:\n    consensus: {consensus}\n    structure: {structure}\n"
                f"    r1_anchor: {ANCHOR}\n    extended_linker: {EXT}\n{extra}"
                f"  artifact_merge:\n    mode: {artifact}\n")
        path = self.root / "config.yaml"
        path.write_text(layout.replace("umi:\n", "umi:\n" + opts) + "library:\n  type: PI-seq\n")
        cfg = load_config(path)
        cfg.chunk_size = 2
        cfg.downsample_enabled = False
        cfg.trace_enabled = True
        cfg.quick_test_read_details = True
        cfg.umi_duckdb_memory_mb = 512
        return cfg

    def evaluate(self, record, cfg=None):
        cfg = cfg or self.config()
        segments = {k: cfg.segment_column(k) for k in ("barcode1", "barcode2", "umi")}
        row = _extract_record(record, cfg.segments, segments, extraction_windows(cfg))[0]
        counts = {s.name: Counter() for s in cfg.segments if s.target != "umi"}
        summary = Counter()
        valid, trace = evaluate_extracted_read(row, cfg, _build_correctors(cfg),
                                                load_fb_annotation(cfg), counts, summary)
        return valid, trace[-1], summary

    def test_dynamic_windows_orientation_thresholds_and_no_hybrids(self):
        for fb in (FB10, FB12):
            with self.subTest(fb=fb):
                true = U1 + fb + U2 + EXT
                j = 8 + len(fb) + 1
                alt = "T" + true[1:j] + "C" + true[j+1:]
                valid, trace, counts = self.evaluate(pair(alt, true, [0, j], {0: 30, j: 34}))
                self.assertEqual(valid["UMI"], U1 + U2)
                self.assertEqual(trace["mate_q"], "30,34")
                self.assertEqual(trace["r2_q"], "19,19")
                self.assertEqual(trace["differences"], "0,9")
                self.assertEqual(counts["paired:corrected_bases"], 2)
                for record in (pair(alt, true, [0]), pair(alt, true, [0, j], {j: 29})):
                    valid, trace, _ = self.evaluate(record)
                    self.assertEqual(trace["paired_status"], "quality_held")
                    self.assertEqual(valid["UMI"], "T" + U1[1:] + "GC" + U2[2:])
        self.assertEqual(self.evaluate(pair(ERROR, CLEAN, [0, 21]),
                                      self.config(extra="    max_differences: 1\n"))[1]["paired_status"],
                         "too_many_differences")

    def test_partial_overlap_ambiguous_anchor_bad_mate_and_shift_are_held(self):
        for record, status in [
            (pair(ERROR, CLEAN[:20], [0, 21]), "incomplete_overlap"),
            (pair(ERROR, CLEAN, [0, 21], anchor=""), "anchor_missing"),
            (pair(ERROR, CLEAN, [0, 21], anchor=ANCHOR*2), "anchor_ambiguous"),
            (pair(ERROR, CLEAN.replace(FB12, FB10), [0, 21]), "mate_unconfirmed"),
            (pair(ERROR, "N"+CLEAN[1:], [0, 21]), "mate_invalid"),
            (pair("T"+CLEAN, CLEAN), "r2_unconfirmed"),
            (pair(CLEAN.replace(LINK, "T"*10), CLEAN), "r2_unconfirmed"),
        ]:
            with self.subTest(status=status):
                valid, trace, _ = self.evaluate(record)
                self.assertIsNotNone(valid)
                self.assertEqual(trace["paired_status"], status)
                self.assertEqual(trace["paired_action"], "keep")

    def test_structure_requires_concordant_long_sequence(self):
        valid, trace, counts = self.evaluate(pair(SHORT))
        self.assertIsNone(valid)
        self.assertEqual(trace["early_start"], "13")
        self.assertEqual(trace["umi_before"], U1 + "CACCCATA")
        self.assertEqual(counts["failure_structure_invalid"], 1)
        for rec in (pair(SHORT, CLEAN), pair(SHORT, anchor=""), pair(SHORT[:-14]+"C"*16),
                    pair(U1 + FB10 + "CACCCATA" + EXT), pair(U1 + FB12 + U2[:-1] + EXT),
                    pair(U1 + FB12 + U2[:-3] + EXT), pair(CLEAN), pair(U1+FB10+U2+EXT)):
            self.assertIsNotNone(self.evaluate(rec)[0])
        self.assertIsNone(self.evaluate(pair(U1 + FB12 + U2[:-4] + EXT))[0])
        self.assertIsNotNone(self.evaluate(pair(SHORT), self.config(structure="audit"))[0])
        self.assertIsNotNone(self.evaluate(pair(SHORT), self.config(structure="off"))[0])
        self.assertIsNone(self.evaluate(pair(SHORT), self.config(consensus="off"))[0])
        cfg = self.config(layout=CONFIG.replace(LINK, LINK + "\n      linker_policy: require_match"))
        self.assertEqual(self.evaluate(pair(SHORT), cfg)[2]["failure_boundary_invalid"], 1)

    def test_config_and_fingerprints(self):
        for extra in ("    max_r2_q: 30\n", "    min_loss: 1\n", "    max_differences: 0\n",
                      "    typo: 2\n", "    max_r2_q: true\n"):
            with self.subTest(extra=extra), self.assertRaises(ConfigError):
                self.config(extra=extra)
        with self.assertRaises(ConfigError):
            self.config(consensus="apply")
        with self.assertRaises(ConfigError):
            self.config(layout=CONFIG.replace(LINK, "AACCGGTTAACC"))
        with self.assertRaises(ConfigError):
            self.config(layout=CONFIG.replace("read: R2", "read: R1"))
        a, b, c = self.config("off","off"), self.config("audit","audit"), self.config()
        self.assertNotEqual(_stage_settings(a, "extract"), _stage_settings(b, "extract"))
        self.assertEqual(_stage_settings(b, "extract"), _stage_settings(c, "extract"))
        self.assertNotEqual(_stage_settings(b, "correct"), _stage_settings(c, "correct"))

    def test_duplicate_ids_formal_quick_parity_resume_and_retirement(self):
        self.inputs([pair(CLEAN), pair(ERROR, CLEAN, [0, 21]), pair(SHORT), pair(SHORT, CLEAN)])
        cfg = self.config("audit", "audit")
        cfg.barcode_workers = 2
        run_pipeline(cfg, ["example"])
        base = cfg.output_dir / "example"
        logs = base / "02_corrected"
        events = logs / "example.paired_umi.parquet"
        composition = base / "03_molecules/example.umi_composition.tsv"
        self.assertEqual(len(list(open_records(logs / "example.valid_reads.parquet"))), 4)
        self.assertEqual({e["paired_action"] for e in open_records(events)}, {"keep"})
        cfg = self.config()
        self.assertEqual(run_step(cfg, "example", "extract")[1], "skipped")
        run_pipeline(cfg, ["example"])
        self.assertEqual(run_step(cfg, "example", "dedup")[1], "skipped")
        qc = json.loads((logs / "example.correction_qc.json").read_text())["paired_umi"]
        self.assertEqual((qc["action_correct"], qc["action_filter"], qc["action_keep"]), (1, 1, 2))
        self.assertEqual({e["source_row"] for e in open_records(events)}, {"0/2", "1/1", "1/2"})
        self.assertEqual(len(list(open_records(logs / "example.valid_reads.parquet"))), 3)
        self.assertEqual(quick_test_sample(cfg, "example", 4)["paired_umi"], qc)
        self.assertIn("Paired UMI", (base / "06_report/example.report.html").read_text())
        for row in open_tsv(composition):
            self.assertEqual(sum(int(row[b]) for b in "ACGT"), int(row["molecules"]))
        run_pipeline(self.config("off", "off"), ["example"])
        self.assertFalse(events.exists())
        self.assertFalse(composition.exists())

    def test_corrected_read_cannot_create_third_clean_parent_vote(self):
        self.inputs([pair(CLEAN), pair(CLEAN), pair(ERROR, CLEAN, [0, 21]),
                     pair(U1 + FB12 + U2[1:] + EXT), pair(SHORT)])
        cfg = self.config(artifact="conservative")
        cfg.artifact_merge = replace(cfg.artifact_merge, min_parent_reads=3)
        cfg.trace_enabled = False
        for step in ("extract", "correct", "dedup"):
            run_step(cfg, "example", step)
        folder = cfg.output_dir / "example"
        ev = list(open_records(folder / "02_corrected/example.umi_evidence.parquet"))
        self.assertEqual(Counter(r["kind"] for r in ev), {"clean":2, "paired_corrected":1, "umi2_deletion":1})
        info = json.loads((folder / "03_molecules/example.umi_artifacts.json").read_text())
        self.assertEqual(info["decisions"]["insufficient_clean_reads"], 1)
        self.assertEqual(info["merged"], 0)
        self.assertEqual(info["reads_after"], 4)
