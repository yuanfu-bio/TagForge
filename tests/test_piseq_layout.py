"""PI-seq defaults, spreadsheet input, migration and CLI checks."""
import csv
import gzip
import io
import json
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from test_paired_umi import CONFIG, FB10, FB12, CLEAN, U1, U2, EXT, ANCHOR, pair
from tagforge.checkpoint import _stage_settings
from tagforge.cli import main
from tagforge.config import ConfigError, load_config
from tagforge.external_tools import ExternalToolVersions
from tagforge.piseq_layout import FIELDS, read_layout, write_template
from tagforge.pipeline import run_pipeline, run_step
from tagforge.columnar import open_records


class LayoutTests(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.layout = self.root / "layout.tsv"
        self.project = self.root / "project.yaml"
        self.panel = self.root / "FB_info.tsv"
        self.panel.write_text(f"FB_ID\tsequence\tantibody_name\nA\t{FB12}\tlong\nB\t{FB10}\tshort\n")
        (self.root/"full.tsv").write_text(f"A\t{FB12}\nB\t{FB10}\n")
        (self.root/"panel.tsv").write_text("FB_ID\tantibody_name\nA\tlong\nB\tshort\n")
        (self.root/"PB, one.txt").write_text("TTTT\n")
        self.rows = [("R1","PB1","4","","PB, one.txt"), ("R2","UMI1","8","",""),
                     ("R2","FB","auto","","full.tsv"),("R2","UMI2","8","","")]
        self.sheet(self.rows)
        sample = self.root / "01_raw" / "example"
        sample.mkdir(parents=True)
        records = [pair(CLEAN), pair(U1[:-1]+FB12+U2+EXT), pair(U1+FB12+U2[1:]+EXT)]
        for k in (1, 2):
            reads = "".join(f"@same/{k}\n{getattr(r, f'r{k}_seq')}\n+\n{getattr(r, f'r{k}_qual')}\n"
                            for r in records)
            with gzip.open(sample / f"example_raw_{k}.fq.gz", "wt") as f:
                f.write(reads)
            (self.root/f"r{k}.fq").write_text(reads)
        for name in ("tagforge.cli", "tagforge.pipeline", "tagforge.quick_test"):
            mock = patch(name+".check_external_tools",return_value=ExternalToolVersions("stub","stub"))
            mock.start()
            self.addCleanup(mock.stop)

    def sheet(self, rows, path=None):
        path = path or self.layout
        with path.open("w",encoding="utf-8-sig",newline="") as fp:
            fp.write("# library\n\n")
            w=csv.writer(fp,delimiter="," if path.suffix==".csv" else "\t")
            w.writerow(FIELDS)
            w.writerows(rows)

    def yaml(self, text="", layout="layout.tsv"):
        self.project.write_text(f"library:\n  layout: {layout}\n"+text)
        return load_config(self.project)

    def cli(self, *args, code=0):
        out = io.StringIO()
        with redirect_stdout(out), redirect_stderr(out):
            actual = main(list(map(str,args)))
        self.assertEqual(actual,code,out.getvalue())
        return out.getvalue()

    def assert_optimized(self, cfg):
        self.assertTrue(cfg.pi_seq_enabled)
        self.assertEqual(cfg.pi_seq_defaults, "on")
        self.assertEqual((cfg.umi_method, cfg.umi_max_distance),("directional",1))
        self.assertEqual((cfg.paired_umi.consensus,cfg.paired_umi.structure),("correct","filter"))
        self.assertEqual((cfg.paired_umi.r1_anchor,cfg.paired_umi.extended_linker),(ANCHOR,EXT))
        self.assertEqual((cfg.confidence.mode,cfg.confidence.high_q),("apply",30))
        self.assertEqual((cfg.artifact_merge.mode,cfg.artifact_merge.min_parent_reads),("conservative",1))
        self.assertEqual(cfg.pi_seq_dominance_threshold,0.8)

    def test_direct_sheet_and_short_yaml_agree_with_each_other(self):
        a = load_config(self.layout)
        self.assert_optimized(a)
        for ext in ("csv","tsv"):
            path = self.root / ("library."+ext)
            self.sheet(self.rows,path)
            for cfg in (load_config(path),self.yaml(layout=path.name)):
                self.assert_optimized(cfg)
                self.assertEqual(a.samples,cfg.samples)
                self.assertEqual(a.segments,cfg.segments)
                for step in ("extract","correct","dedup","matrix"):
                    self.assertEqual(_stage_settings(a,step),_stage_settings(cfg,step))
            result=self.cli("validate-config","--config",path)
            self.assertIn("FB[8:18]",result)
            self.assertIn("FB[8:20]",result)
            self.assertIn("min_parent_reads=1",result)

    def test_original_yaml_inherits_defaults_and_explicit_modes_win(self):
        self.project.write_text(CONFIG)
        cfg = load_config(self.project)
        self.assertEqual(cfg.pi_seq_defaults,"off")
        self.assertFalse(any(m.enabled for m in (cfg.paired_umi,cfg.confidence,cfg.artifact_merge)))
        for base in (CONFIG,CONFIG.replace("      downstream_linker: GAAGTCACCC\n","")):
            self.project.write_text(base+"library: PI-seq\n")
            self.assert_optimized(load_config(self.project))
        cfg = self.yaml("umi:\n  confidence:\n    mode: off\n  paired_umi:\n    consensus: audit\n"
                        "correction_umi:\n  artifact_merge:\n    mode: audit\n    min_parent_reads: 3\n"
                        "pi_seq:\n  dominance_threshold: 0.9\n")
        self.assertEqual(cfg.confidence.mode,"off")
        self.assertEqual(cfg.paired_umi.consensus,"audit")
        self.assertEqual((cfg.artifact_merge.mode,cfg.artifact_merge.min_parent_reads),("audit",3))
        self.assertEqual(cfg.pi_seq_dominance_threshold,0.9)
        cfg = self.yaml("pi_seq:\n  optimized: false\n")
        self.assertFalse(any(m.enabled for m in (cfg.paired_umi,cfg.confidence,cfg.artifact_merge)))
        cfg = self.yaml("umi:\n  paired_umi:\n    consensus: off\n    structure: off\n")
        self.assertFalse(cfg.paired_umi.enabled)
        self.assertFalse(cfg.confidence.enabled)
        self.assertEqual(cfg.artifact_merge.min_parent_reads,3)

    def test_direct_pipeline_recovers_short_read_and_applies_1_to_1(self):
        cfg = load_config(self.layout)
        run_pipeline(cfg,["example"])
        detail=cfg.output_dir/"example"/"03_molecules"
        report=json.loads((detail/"example.umi_artifacts.json").read_text())
        self.assertEqual((report["merged"],report["recovered_reads"],report["one_to_one_candidates"]),(1,1,2))
        mols=list(open_records(detail/"example.molecule_detail.rmMP.parquet"))
        self.assertEqual([(m["corrected_umi"],int(m["reads_count"])) for m in mols],[(U1+U2,3)])
        self.assertTrue((detail/"example.molecule_confidence.parquet").is_file())
        self.assertEqual(run_step(cfg,"example","extract")[1],"skipped")
        self.sheet([("R1_RC","anchor","","ACGTACGT",""),*self.rows])
        self.assertNotEqual(_stage_settings(cfg,"extract"),_stage_settings(load_config(self.layout),"extract"))

    def test_preview_and_templates_need_no_data_and_protect_edits(self):
        out=self.root/"new run"/"settings.yaml"
        self.cli("init-config","--library","PI-seq","--out",out)
        sheet=out.with_suffix(".tsv")
        self.assertIn("settings.tsv",out.read_text())
        preview=self.cli("show-layout","--config",sheet)
        self.assertIn("PB5[52:60]",preview)
        self.assertIn("FB(auto)",preview)
        csv_path=out.with_suffix(".csv")
        self.cli("init-config","--out",csv_path)
        self.assertEqual(self.cli("show-layout","--config",csv_path),preview)
        sheet.write_text("my changes")
        self.cli("init-config","--out",out,"--library","pi-seq",code=2)
        self.assertEqual(sheet.read_text(),"my changes")
        self.cli("init-config","--out",out,"--library","pi-seq","--force")
        self.assertEqual(read_layout(sheet),read_layout(csv_path))

    def test_coordinates_come_from_order_and_lengths(self):
        write_template(self.layout)
        data=self.layout.read_text()
        self.layout.write_text(data.replace("R1\tlinker\t\tGTCA","R1\tskip\t22\t\t\nR1\tlinker\t\tTTCAGTCA")
                               .replace("UMI1\t8","UMI1\t6").replace("UMI2\t8","UMI2\t9"))
        cfg=read_layout(self.layout)[0]
        pbs=cfg["barcode1"]["segments"]
        self.assertEqual([s["start"] for s in pbs],[30,42,54,66,78])
        self.assertEqual(pbs[0]["left_linker"],"TTCAGTCA")
        self.assertEqual(pbs[0]["right_linker"],pbs[1]["left_linker"])
        fb=cfg["barcode2"]["segments"][0]
        self.assertEqual((fb["start"],fb["downstream_linker_offset"]),(6,9))
        self.assertEqual(cfg["umi"]["segments"][0]["offset"],-6)

    def test_custom_motifs_and_relative_whitelist_paths(self):
        sub=self.root/"designs"
        sub.mkdir()
        custom=sub/"custom.tsv"
        rows=[("R1","PB1","4","","../PB, one.txt"),("R1_RC","anchor","","aaacccggg",""),
              self.rows[1],("R2","FB","","",""),self.rows[3],
              ("R2","linker","","AACCGGTT",""),("R2","extension","","GTTTCAAC","")]
        self.sheet(rows, custom)
        x=self.yaml(layout="designs/custom.tsv")
        self.assertEqual(x.segments[0].whitelist,self.root/"PB, one.txt")
        self.assertEqual(x.paired_umi.r1_anchor,"AAACCCGGG")
        self.assertEqual(x.paired_umi.extended_linker,"AACCGGTTGTTTCAAC")
        self.assertEqual(set(x.variable_barcodes),{FB10,FB12})
        with self.assertRaisesRegex(ConfigError,"conflicts"):
            self.yaml("umi:\n  paired_umi:\n    r1_anchor: AATTCCTT\n",layout="designs/custom.tsv")
        self.sheet(rows[:-1],custom)
        with self.assertRaisesRegex(ConfigError,"extension"):
            read_layout(custom)

    def test_bad_table_points_to_source(self):
        for row,expected in [
                (("R1","PB2",4,"","x"),"expected PB1"),
                (("R1","PB1",0,"","x"),"positive integer"),
                (("R1","PB1",4,"",""),"whitelist"),
                (("R1","PB1",4,"A","x"),"sequence"),
                (("R1","linker","","ATXN",""),"ACGT"),
                (("R1_RC","anchor","","GG",""),"8 bases"),
                (("R2","UMI2",8,"",""),"expected UMI1"),
                (("R2","FB",10,"",""),"auto"),
                (("R1","other",8,"",""),"unexpected"),
                (("R2","UMI1",8,"","","extra"),"too many columns")]:
            with self.subTest(row=row),self.assertRaisesRegex(ConfigError,"layout.tsv:4: .*"+expected):
                self.sheet([row,*self.rows])
                read_layout(self.layout)
        self.layout.write_text("read,segment,length,sequence,whitelist\n")
        self.assertIn("delimiter",self.cli("show-layout","--config",self.layout,code=2))

    def test_standard_config_subfolder_uses_project_root(self):
        config_dir = self.root / "00_config"
        config_dir.mkdir()
        sheet = config_dir / "run.tsv"
        self.cli("init-config", "--library", "pi-seq", "--out", config_dir / "run.yaml")
        (config_dir / "FB_info.tsv").write_bytes(self.panel.read_bytes())
        for name in ("PB, one.txt", "full.tsv"):
            (config_dir / name).write_bytes((self.root / name).read_bytes())
        self.sheet(self.rows, sheet)
        for path in (sheet, sheet.with_suffix(".yaml")):
            cfg = load_config(path)
            self.assertEqual(cfg.workdir, self.root)
            self.assertEqual(cfg.output_dir, self.root / "02_output")
            self.assertEqual(cfg.fb_info, config_dir / "FB_info.tsv")
            self.assertEqual(cfg.samples[0].sample, "example")
            self.assert_optimized(cfg)

    def test_mixed_sources_are_rejected(self):
        for spec in ("barcode1: []","barcode2: []","segments: []","umi:\n  segments: []",
                     "barcode: []","library_type: standard","library_type: pb-cb"):
            with self.subTest(spec=spec), self.assertRaises(ConfigError):
                self.yaml(spec+"\n")
        with self.assertRaisesRegex(ConfigError,"does not exist"):
            self.yaml(layout="missing.tsv")

    def test_incompatible_fixed_layout_stays_explicit(self):
        reference=Path(__file__).resolve().parents[1]/"configs/config.example.yaml"
        text=reference.read_text().replace("workdir: ..",f"workdir: {reference.parent.parent}")
        self.project.write_text(text+"\nlibrary: PI-seq\n")
        with self.assertLogs("tagforge.config",level="WARNING"):
            cfg=load_config(self.project)
        self.assertEqual(cfg.pi_seq_defaults,"legacy")
        self.assertTrue(cfg.pi_seq_enabled)
        self.assertFalse(cfg.paired_umi.enabled or cfg.confidence.enabled or cfg.artifact_merge.enabled)
        self.project.write_text(self.project.read_text()+"pi_seq:\n  optimized: true\n")
        with self.assertRaisesRegex(ConfigError,"pi_seq.optimized requires"):
            load_config(self.project)

    def test_per_pb_linker_selection_from_sheet(self):
        rows=[("R1","linker","","ACGT",""), *self.rows]
        for index,choice in [(1,"length_position"), (0,"length_position"), (1,"typo")]:
            with self.subTest(index=index,choice=choice):
                with self.layout.open("w",newline="") as fp:
                    w=csv.writer(fp,delimiter="\t")
                    w.writerow([*FIELDS,"linker_strategy"])
                    for i,row in enumerate(rows):
                        w.writerow([*row,choice if i==index else ""])
                if index!=1 or choice=="typo":
                    with self.assertRaisesRegex(ConfigError,"linker_strategy"):
                        load_config(self.layout)
                    continue
                cfg = load_config(self.layout)
                self.assertEqual(cfg.segments[0].linker_strategy,choice)
                self.assertIn(choice,self.cli("show-layout","--config",self.layout))
                self.assertIn(choice,self.cli("validate-config","--config",self.layout))
