"""Layout tests use a short FB that is also the prefix of a longer one."""
from collections import Counter
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

from tagforge.barcode_correct import _build_correctors, evaluate_extracted_read, load_fb_annotation
from tagforge.checkpoint import _stage_settings
from tagforge.columnar import open_records
from tagforge.config import ConfigError, load_config
from tagforge.external_tools import ExternalToolVersions
from tagforge.extract import _extract_record
from tagforge.fastq import PairedRead
from tagforge.io_utils import open_tsv
from tagforge.pipeline import run_pipeline
from tagforge.quick_test import quick_test_sample


SHORT = "CGCGAGATAC"
LONG = SHORT + "GA"
THIRD = "TAATAGACCTTGCAG"
U1, U2, LINK = "ACGTACGT", "GATTTAGC", "GAAGTCACCC"

CONFIG = """project:
  workdir: .
  output_dir: out
samples:
  - sample: example
    r1: r1.fq
    r2: r2.fq
barcode2_annotation:
  fb_info: panel.tsv
barcode1:
  name: PB
  segments:
    - segment: PB
      read: R1
      method: fixed
      start: 0
      length: 4
      correction:
        enabled: false
barcode2:
  name: FB
  segments:
    - segment: FB
      read: R2
      method: variable
      start: 8
      length: auto
      whitelist: full.tsv
      downstream_linker: GAAGTCACCC
umi:
  name: UMI
  segments:
    - segment: UMI1
      read: R2
      method: relative
      anchor: FB.start
      offset: -8
      length: 8
    - segment: UMI2
      read: R2
      method: relative
      anchor: FB.end
      offset: 0
      length: 8
"""


class MixedLayoutTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        for name in ("r1.fq", "r2.fq"):
            (self.root / name).touch()
        self.whitelist = self.root / "full.tsv"
        self.panel = self.root / "panel.tsv"
        self.whitelist.write_text(f"A\t{SHORT}\nB\t{LONG}\nC\t{THIRD}\n")
        self.panel.write_text("FB_ID\tantibody_name\nA\tshort\nB\tlong\nC\tthird\n")

    def config(self, text=CONFIG):
        path = self.root / "config.yaml"
        path.write_text(text)
        return load_config(path)

    def read(self, seq, cfg=None):
        cfg = cfg or self.config()
        record = PairedRead("test", "TTTT", "IIII", seq, "I" * len(seq))
        columns = {t: cfg.segment_column(t) for t in ("barcode1", "barcode2", "umi")}
        row, _ = _extract_record(record, cfg.segments, columns)
        counters = {s.name: Counter() for s in cfg.segments}
        stats = Counter()
        valid, trace = evaluate_extracted_read(
            row, cfg, _build_correctors(cfg), load_fb_annotation(cfg), counters, stats)
        self.assertEqual(stats["combined_valid"] + sum(
            n for k, n in stats.items() if k.startswith("failure_")), 1)
        return valid, stats, trace

    def test_both_shared_prefix_directions_and_novel_length(self):
        cfg = self.config()
        for fb, name in [(SHORT, "short"), (LONG, "long"), (THIRD, "third")]:
            with self.subTest(fb=fb):
                valid, stats, _ = self.read(U1 + fb + U2 + LINK, cfg)
                self.assertEqual(valid["FB_sequence"], fb)
                self.assertEqual(valid["FB_name"], name)
                self.assertEqual(valid["UMI"], U1 + U2)
                self.assertEqual(stats[f"layout:fb_{len(fb)}nt:linker_match"], 1)

    def test_tied_prefix_without_linker_is_ambiguous_in_either_order(self):
        for values in ((SHORT, LONG), (LONG, SHORT)):
            self.whitelist.write_text("\n".join(values))
            self.panel.write_text(f"A\t{SHORT}\tshort\nB\t{LONG}\tlong\n")
            valid, stats, _ = self.read(U1 + SHORT + U2 + "T" * 15)
            self.assertIsNone(valid)
            self.assertEqual(stats["failure_barcode_ambiguous"], 1)
            self.assertEqual(stats["layout:ambiguous"], 1)

    def test_unknown_panel_label_cannot_force_shorter_match(self):
        self.panel.write_text(f"A\t{SHORT}\tshort\n")
        valid, stats, _ = self.read(U1 + LONG + U2 + LINK)
        self.assertIsNone(valid)
        self.assertEqual(stats["failure_annotation_missing"], 1)
        self.assertEqual(stats["missing_annotation:" + LONG], 1)

    def test_linker_can_override_an_exact_prefix_or_veto_a_conflict(self):
        # One error in the long extension still leaves the short prefix intact.
        valid, _, _ = self.read(U1 + SHORT + "GT" + U2 + LINK)
        self.assertEqual(valid["FB_sequence"], LONG)
        self.assertEqual(valid["UMI"], U1 + U2)
        valid, stats, _ = self.read(U1 + SHORT + "CT" + U2 + LINK)
        self.assertIsNone(valid)
        self.assertEqual(stats["layout:ambiguous"], 1)

    def test_disabled_correction_only_accepts_exact_candidates(self):
        cfg = self.config(CONFIG.replace("      start: 8", "      start: 8\n      correction:\n        enabled: false"))
        valid, _, _ = self.read(U1 + THIRD + U2 + LINK, cfg)
        self.assertEqual(valid["FB_sequence"], THIRD)
        valid, stats, _ = self.read(U1 + THIRD[:-1] + "A" + U2 + LINK, cfg)
        self.assertIsNone(valid)
        self.assertEqual(stats["failure_barcode_invalid"], 1)

    def test_n_in_umi_is_rejected_but_n_in_flanking_window_is_ignored(self):
        valid, _, _ = self.read(U1 + SHORT + U2 + LINK + "N", self.config())
        self.assertEqual(valid["UMI"], U1 + U2)
        valid, stats, _ = self.read(U1 + LONG + U2[:-1] + "N" + LINK)
        self.assertIsNone(valid)
        self.assertEqual(stats["failure_umi_invalid"], 1)

    def test_right_shift_and_substitution_reposition_both_umis(self):
        valid, stats, trace = self.read("G" + U1 + THIRD[:-1] + "A" + U2 + LINK)
        self.assertEqual(valid["FB_sequence"], THIRD)
        self.assertEqual(valid["UMI"], U1 + U2)
        self.assertEqual(trace[-1]["shift_distance"], 1)
        self.assertEqual(trace[-1]["correction_type"], "shift_and_mismatch")

    def test_negative_start_or_truncated_end_never_wraps_or_pads(self):
        for seq, which in [(U1[1:] + LONG + U2 + LINK, "UMI1"), (U1 + THIRD + U2[:-1], "UMI2")]:
            with self.subTest(which=which):
                valid, stats, _ = self.read(seq)
                self.assertIsNone(valid)
                self.assertEqual(stats["failure_umi_invalid"], 1)
                self.assertEqual(stats[f"layout:{which}:out_of_bounds"], 1)

    def test_short_read_can_contain_complete_short_layout(self):
        valid, stats, _ = self.read(U1 + SHORT + "CT" + U2[2:])
        self.assertEqual(valid["UMI"], U1 + "CT" + U2[2:])
        self.assertEqual(stats["layout:fb_10nt:linker_unconfirmed"], 1)

    def test_fixed_anchor_and_spacer(self):
        self.panel.write_text(f"A\t{SHORT}\tshort\n")
        self.whitelist.write_text(SHORT)
        cfg = self.config(CONFIG.replace("variable", "fixed").replace("length: auto", "length: 10")
                          .replace("      downstream_linker: GAAGTCACCC\n", "").replace("offset: 0", "offset: 2"))
        valid, _, _ = self.read(U1 + SHORT + "TA" + U2 + LINK, cfg)
        self.assertEqual(valid["UMI"], U1 + U2)

    def test_full_panel_without_separate_whitelist(self):
        self.panel.write_text(f"FB_ID\tsequence\tantibody_name\nA\t{SHORT}\tshort\nB\t{LONG}\tlong\n")
        cfg = self.config(CONFIG.replace("      whitelist: full.tsv\n", ""))
        valid, _, _ = self.read(U1 + LONG + U2 + LINK, cfg)
        self.assertEqual(valid["FB_sequence"], LONG)

    def test_reject_truncated_or_duplicate_or_inconsistent_id(self):
        for panel in (f"B\t{SHORT}\told\n", f"X\t{LONG}\tnew\n",
                      "FB_ID\tantibody_name\nX\tunknown\n",
                      f"FB_ID\tseq\tantibody_name\nA\t{LONG}\twrong\n",
                      f"A\t{SHORT}\ttag\nB\t{LONG}\ttag\n"):
            self.panel.write_text(panel)
            with self.assertRaises(ConfigError):
                self.config()

    def test_invalid_anchor_or_method(self):
        for before, after in (("FB.end", "PB.end"), ("FB.end", "UMI1.end"),
                              ("offset: -8", "offset: -7"), ("offset: -8", "offset: -9"),
                              ("length: auto", "length: 10"), ("FB.end", "FB.unknown")):
            with self.subTest(after=after), self.assertRaises(ConfigError):
                self.config(CONFIG.replace(before, after))

    def test_checkpoint_covers_linker_identity_and_window_size(self):
        base = self.config()
        tail = self.config(CONFIG.replace(LINK, "T" * len(LINK)))
        self.assertEqual(_stage_settings(base, "extract"), _stage_settings(tail, "extract"))
        self.assertNotEqual(_stage_settings(base, "correct"), _stage_settings(tail, "correct"))
        moved = self.config(CONFIG.replace("offset: 0", "offset: 1"))
        self.assertNotEqual(_stage_settings(base, "extract"), _stage_settings(moved, "extract"))

    def boundary_config(self, policy="report", radius=3, linker=LINK):
        return self.config(CONFIG.replace(LINK, f"{linker}\n      linker_policy: {policy}"
                                          f"\n      linker_search_radius: {radius}"))

    def test_gap_check_is_diagnostic_by_default_and_never_repairs(self):
        # Isolate the gap from competing FB lengths at the same linker position.
        self.whitelist.write_text(f"C\t{THIRD}\n")
        self.panel.write_text(f"C\t{THIRD}\tthird\n")
        cfg = self.config()
        reject = self.boundary_config("reject_conflicts")
        for gap in range(5, 12):
            with self.subTest(gap=gap):
                seq = U1 + THIRD + "T" * gap + LINK
                status = "gap_short" if gap < 8 else "gap_long" if gap > 8 else "normal"
                valid, stats, trace = self.read(seq, cfg)
                self.assertEqual(valid["UMI"], U1 + seq[23:31])
                self.assertEqual(trace[-1]["observed_gap"], str(gap))
                self.assertEqual(trace[-1]["linker_start"], str(23 + gap))
                self.assertEqual(trace[-1]["boundary_status"], status)
                self.assertEqual(stats["boundary:" + status], 1)
                kept, filtered, _ = self.read(seq, reject)
                self.assertEqual(kept, valid if gap == 8 else None)
                self.assertEqual(filtered["failure_boundary_invalid"], int(gap != 8))

    def test_competing_length_veto_precedes_gap_filter(self):
        # 15+5 and 12+8 put the linker at the same base, but no 12-nt FB matches.
        for policy in ("report", "reject_conflicts", "require_match"):
            valid, stats, trace = self.read(U1 + THIRD + "TTTTT" + LINK, self.boundary_config(policy))
            self.assertIsNone(valid)
            self.assertEqual(trace[-1]["boundary_status"], "fb_ambiguous")
            self.assertEqual(stats["failure_barcode_ambiguous"], 1)
            self.assertEqual(stats["failure_boundary_invalid"], 0)

    def test_rigid_shift_and_local_gap_are_independent(self):
        cfg = self.boundary_config("reject_conflicts")
        # Longest FB, maximum positive shift and a linker at the last searched base.
        for gap, status, shift in ((8, "shifted", 1), (7, "gap_short", 0), (11, "gap_long", 4)):
            valid, _, trace = self.read("C" + U1 + THIRD + "T" * gap + LINK, cfg)
            self.assertEqual(trace[-1]["fb_start"], "9")
            self.assertEqual(trace[-1]["boundary_status"], status)
            self.assertEqual(trace[-1]["linker_shift"], str(shift))
            self.assertEqual(valid is not None, gap == 8)
        valid, stats, _ = self.read(U1[1:] + THIRD + U2 + LINK, cfg)
        self.assertIsNone(valid)
        self.assertEqual(stats["failure_umi_invalid"], 1)
        self.assertFalse(any(k.startswith("boundary:") for k in stats))

    def test_missing_truncated_and_repeated_linkers_are_distinct(self):
        for policy in ("report", "reject_conflicts", "require_match"):
            for tail, name in (("T" * 20, "linker_missing"), (LINK[:4], "linker_truncated"),
                               ("AAAAA", "linker_ambiguous")):
                with self.subTest(policy=policy, name=name):
                    cfg = self.boundary_config(policy, linker="AAAA" if name == "linker_ambiguous" else LINK)
                    valid, _, trace = self.read(U1 + THIRD + U2 + tail, cfg)
                    self.assertEqual(trace[-1]["boundary_status"], name)
                    self.assertNotIn("observed_gap", trace[-1])
                    keep = policy == "report" or (policy == "reject_conflicts" and name != "linker_ambiguous")
                    self.assertEqual(valid is not None, keep)

    def test_explicit_spacer_and_custom_radius(self):
        cfg = self.config(CONFIG.replace(LINK, LINK + "\n      downstream_linker_offset: 10"
                                         "\n      linker_search_radius: 1\n      linker_policy: require_match"))
        for extra, expected in [(0, "linker_missing"), (1, "gap_short"), (2, "normal"), (3, "gap_long")]:
            valid, _, rows = self.read(U1 + THIRD + U2 + "C" * extra + LINK + "T" * 12, cfg)
            self.assertEqual(rows[-1]["boundary_status"], expected)
            self.assertEqual(valid is not None, extra == 2)

    def test_boundary_config_validation_and_reuse(self):
        for replacement in ("linker_policy: report", "linker_search_radius: 2",
                            "downstream_linker: ACGT\n      linker_policy: unknown",
                            "downstream_linker: ACGT\n      linker_search_radius: -1",
                            "downstream_linker: ACGT\n      downstream_linker_offset: 7"):
            with self.subTest(replacement=replacement), self.assertRaises(ConfigError):
                self.config(CONFIG.replace("downstream_linker: " + LINK, replacement))
        a = self.boundary_config()
        b = self.boundary_config("reject_conflicts")
        self.assertEqual(_stage_settings(a, "extract"), _stage_settings(b, "extract"))
        self.assertNotEqual(_stage_settings(a, "correct"), _stage_settings(b, "correct"))
        self.assertNotEqual(_stage_settings(a, "extract"), _stage_settings(self.boundary_config(radius=4), "extract"))

    def test_quick_and_formal_boundary_counts_trace_and_reports(self):
        cfg = self.boundary_config("reject_conflicts")
        cfg.downsample_enabled = False
        cfg.quick_test_read_details = True
        cfg.chunk_size = 2
        cfg.barcode_workers = 2
        reads = [U1 + SHORT + U2 + LINK, U1 + LONG + U2 + LINK,
                 U1 + THIRD + U2[:7] + LINK, U1 + THIRD + U2 + "T" + LINK,
                 U1 + THIRD + U2 + "T" * 20, U1[1:] + THIRD + U2 + LINK]
        for mate, seqs in ((1, ["TTTT"] * len(reads)), (2, reads)):
            # Duplicate names should still be distinguishable in quick-test details.
            (self.root / f"r{mate}.fq").write_text("".join(
                f"@dup/{mate}\n{s}\n+\n{'I' * len(s)}\n" for s in seqs))
        versions = ExternalToolVersions("test", "test")
        with patch("tagforge.quick_test.check_external_tools", return_value=versions):
            quick = quick_test_sample(cfg, "example", len(reads))
        details = list(open_tsv(quick["read_qc"]))
        self.assertEqual([r["read_index"] for r in details], list("123456"))
        self.assertEqual([r["rejection_reason"] for r in details],
                         ["", "", "boundary_invalid", "boundary_invalid", "", "umi_invalid"])
        self.assertIn("FB and downstream linker", quick["html"].read_text())
        with patch("tagforge.pipeline.check_external_tools", return_value=versions):
            run_pipeline(cfg, ["example"])
        root = cfg.output_dir / "example"
        corrected = root / "02_corrected"
        meta = json.loads((corrected / "example.correction_qc.json").read_text())
        metrics = {r["metric"]: r["value"] for r in open_tsv(quick["stats"]) if r["scope"] == "boundary"}
        self.assertEqual(metrics, {key: str(v) for key, v in meta["boundary"].items()})
        self.assertEqual((metrics["examined"], metrics["filtered"]), ("5", "2"))
        valid = list(open_records(corrected / "example.valid_reads.parquet"))
        self.assertEqual([r["FB_sequence"] for r in valid], [SHORT, LONG, THIRD])
        trace = [r for r in open_records(corrected / "example.barcode_correction_trace.parquet")
                 if r["segment_name"] == "FB"]
        self.assertEqual([r["boundary_status"] for r in trace], [r["boundary_status"] for r in details])
        self.assertIn("FB and downstream linker", (root / "06_report/example.report.html").read_text())
        with ZipFile(root / "06_report/example.report.xlsx") as workbook:
            self.assertIn(b"FB and linker", workbook.read("xl/workbook.xml"))
