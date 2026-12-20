"""Translate a PI-seq read-order CSV/TSV into TagForge's existing segment schema."""
from __future__ import annotations

import csv
from dataclasses import replace
import json
from pathlib import Path
import re

from .config import ConfigError, _as_bool

R1_ANCHOR = "GAGAATTCCA"
LINKER = "GAAGTCACCC"
EXTENSION = "ATATAAGAAA"
FIELDS = ("read", "segment", "length", "sequence", "whitelist")
TABLE_SUFFIXES = {".csv", ".tsv"}


def example_rows():
    """Example in physical read order. Each shared linker is specified once."""
    yield "R1", "linker", "", "GTCA", ""
    for i, linker in enumerate(("AACC", "ACAG", "CCTA", "GGAA", "TTTCTTAT"), 1):
        yield "R1", f"PB{i}", 8, "", f"whitelists/PI_{i}.txt"
        yield "R1", "linker", "", linker, ""
    yield "R1_RC", "anchor", "", R1_ANCHOR, ""
    yield "R2", "UMI1", 8, "", ""
    yield "R2", "FB", "auto", "", "whitelists/FB_full.tsv"
    yield "R2", "UMI2", 8, "", ""
    yield "R2", "linker", "", LINKER, ""
    yield "R2", "extension", "", EXTENSION, ""


def write_template(path):
    with path.open("w", encoding="utf-8", newline="") as fp:
        writer = csv.writer(fp, delimiter="," if path.suffix.lower() == ".csv" else "\t", lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(example_rows())


def _records(path):
    if path.suffix.lower() not in TABLE_SUFFIXES:
        raise ConfigError(f"{path}: library.layout must be a .csv or .tsv file")
    delimiter = "," if path.suffix.lower() == ".csv" else "\t"
    with path.open(encoding="utf-8-sig", newline="") as fp:
        rows = csv.reader(fp, delimiter=delimiter, strict=True)
        header = None
        try:
            for values in rows:
                if not any(v.strip() for v in values) or values[0].lstrip().startswith("#"):
                    continue
                where = f"{path}:{rows.line_num}"
                values = [v.strip() for v in values]
                if header is None:
                    header = [v.lower() for v in values]
                    if sorted(header) not in (sorted(FIELDS), sorted((*FIELDS, "linker_strategy"))):
                        raise ConfigError(f"{where}: expected columns {', '.join(FIELDS)} exactly once, optional linker_strategy. "
                                          "Check the delimiter and .csv/.tsv extension.")
                    continue
                if len(values) > len(header):
                    raise ConfigError(f"{where}: too many columns. Quote paths containing the delimiter.")
                row = dict.fromkeys(header, "")
                row.update(zip(header, values))
                yield where, row
        except csv.Error as exc:
            raise ConfigError(f"{path}:{rows.line_num}: {exc}") from exc
    if header is None:
        raise ConfigError(f"{path}: empty PI-seq layout")


def _parse_row(path, where, row):
    read, part = row["read"].upper(), row["segment"].upper()
    pb = read == "R1" and re.fullmatch(r"PB[1-9][0-9]*", part)
    valid = {"R1": ("LINKER", "SKIP"), "R1_RC": ("ANCHOR",),
             "R2": ("UMI1", "FB", "UMI2", "LINKER", "EXTENSION")}
    if not pb and part not in valid.get(read, ()):
        raise ConfigError(f"{where}: unexpected {read} / {part}. Use R1 skip/linker/PB1…PBn, "
                          "R1_RC anchor or R2 UMI1/FB/UMI2/linker/extension.")
    strategy = row.get("linker_strategy", "").lower()
    if strategy and (not pb or strategy not in ("legacy_shortest", "length_position")):
        raise ConfigError(f"{where}: linker_strategy is only for R1 PB rows. "
                          "Use legacy_shortest, length_position or leave blank.")
    seq = row["sequence"].upper()
    size = row["length"]
    whitelist = row["whitelist"]
    if whitelist and not (pb or part == "FB"):
        raise ConfigError(f"{where}: only PB and FB rows use a whitelist")
    if pb and not whitelist:
        raise ConfigError(f"{where}: {part} requires its PB whitelist path")
    if whitelist:
        p = Path(whitelist).expanduser()
        whitelist = str(p if p.is_absolute() else (path.parent / p).resolve())
    if part in ("LINKER", "EXTENSION", "ANCHOR"):
        if not seq or set(seq) - set("ACGT") or size:
            raise ConfigError(f"{where}: {part} needs an ACGT sequence and a blank length")
        if (part == "ANCHOR" or (read == "R2" and part == "LINKER")) and len(seq) < 8:
            raise ConfigError(f"{where}: {read} {part} must have at least 8 bases")
        length = len(seq)
    elif seq:
        raise ConfigError(f"{where}: leave sequence blank for {part}")
    elif part == "FB":
        if size.lower() not in ("", "auto"):
            raise ConfigError(f"{where}: set FB length to auto. Its full lengths come from the whitelist or panel.")
        length = None
    else:
        if not size.isdecimal() or int(size) < 1:
            raise ConfigError(f"{where}: {part} length must be a positive integer")
        length = int(size)
    return read, part, length, seq, whitelist, strategy


def read_layout(path):
    """Return direct barcode sections and the two overlap motifs, without reading FASTQ."""
    reads = {"R1": [], "R2": [], "R1_RC": []}
    for where, row in _records(path):
        read, *fields = _parse_row(path, where, row)
        reads[read].append((where, *fields))

    r1 = reads["R1"]
    pbs = []
    start = 0
    for i, (where, part, length, seq, whitelist, strategy) in enumerate(r1):
        if part.startswith("PB"):
            if part != f"PB{len(pbs)+1}":
                raise ConfigError(f"{where}: expected PB{len(pbs)+1}, found {part}. Keep PBs in read order.")
            segment = dict(segment=part, read="R1", length=length, start=start, whitelist=whitelist)
            if i and r1[i-1][1] == "LINKER":
                segment["left_linker"] = r1[i-1][3]
            if i+1 < len(r1) and r1[i+1][1] == "LINKER":
                segment["right_linker"] = r1[i+1][3]
            if strategy:
                if not ("left_linker" in segment or "right_linker" in segment):
                    raise ConfigError(f"{where}: linker_strategy needs an adjacent linker")
                segment["linker_strategy"] = strategy
            pbs.append(segment)
        elif part == "LINKER" and not ((i and r1[i-1][1].startswith("PB")) or
                                        (i+1 < len(r1) and r1[i+1][1].startswith("PB"))):
            raise ConfigError(f"{where}: R1 linker must be next to a PB. Use skip for an ignored region.")
        start += length
    if not pbs:
        raise ConfigError(f"{path}: missing R1 PB1")
    anchors = reads["R1_RC"]
    if len(anchors) > 1:
        raise ConfigError(f"{anchors[1][0]}: duplicate R1_RC anchor")
    r2 = reads["R2"]
    expected = ("UMI1", "FB", "UMI2", "LINKER", "EXTENSION")
    for i, (where, part, *_rest) in enumerate(r2):
        if i >= len(expected) or expected[i] != part:
            want = expected[i] if i < len(expected) else "end of R2"
            raise ConfigError(f"{where}: expected {want}, found {part}. R2 order is UMI1, FB, UMI2, linker, extension.")
    if len(r2) < 3:
        raise ConfigError(f"{path}: missing R2 {expected[len(r2)]}. R2 must start with UMI1, FB, UMI2.")
    left, right = r2[0][2], r2[2][2]
    linker = r2[3][3] if len(r2) >= 4 else LINKER
    motifs = {}
    if anchors:
        motifs["r1_anchor"] = anchors[0][3]
    if len(r2) == 5:
        extended = linker + r2[4][3]
        if len(extended) < 16:
            raise ConfigError(f"{r2[4][0]}: R2 linker + extension must have at least 16 bases")
        motifs["extended_linker"] = extended
    elif linker != LINKER:
        raise ConfigError(f"{r2[3][0]}: add the R2 extension after a custom linker")
    return {
        "barcode1": dict(name="PB", segments=pbs),
        "barcode2": dict(name="FB", segments=[
            dict(segment="FB", read="R2", method="variable", start=left, length="auto",
                 whitelist=r2[1][4] or None, downstream_linker=linker, downstream_linker_offset=right)]),
        "umi": dict(name="UMI", segments=[
            dict(segment="UMI1", read="R2", method="relative", anchor="FB.start", offset=-left, length=left),
            dict(segment="UMI2", read="R2", method="relative", anchor="FB.end", offset=0, length=right)]),
    }, motifs


def table_project(path):
    """A standalone sheet follows the usual project/00_config convention or lives at root."""
    raw = {"library": {"type": "PI-seq", "layout": path.name}}
    if path.parent.name == "00_config":
        raw["project"] = {"workdir": ".."}
        raw["barcode2_annotation"] = {"fb_info": "00_config/FB_info.tsv"}
    return raw


def expand_layout(raw, path):
    """Merge the sheet with run settings, never silently shadow an inline layout."""
    library = raw.get("library")
    if not isinstance(library, dict) or "layout" not in library:
        return None
    for value in (library.get("type", "PI-seq"), raw.get("library_type", "PI-seq")):
        if str(value).strip().lower().replace("_", "-") != "pi-seq":
            raise ConfigError("library.layout currently supports PI-seq only")
    library.setdefault("type", "PI-seq")
    name = library["layout"]
    if not isinstance(name, str) or not name.strip():
        raise ConfigError("library.layout requires a CSV or TSV path")
    layout = (path.parent / Path(name).expanduser()).resolve()
    if not layout.is_file():
        raise ConfigError(f"PI-seq layout does not exist: {layout}")
    if any(key in raw for key in ("segments", "barcode", "barcode1", "barcode2")):
        raise ConfigError("Use either library.layout or inline barcode/segment definitions")
    options = raw.get("umi", {})
    if not isinstance(options, dict) or {"segments", "target", "name"} & options.keys():
        raise ConfigError("library.layout already defines the UMI segments and name")
    sections, motifs = read_layout(layout)
    sections["umi"].update(options)
    raw.update(sections)
    if motifs:
        paired = _section(raw, "paired_umi")
        for key, value in motifs.items():
            if key in paired and paired[key] != value:
                raise ConfigError(f"{layout}: {key} conflicts with paired_umi.{key} in the YAML")
            paired[key] = value
    if "barcode2_annotation" not in raw:
        raw["barcode2_annotation"] = {"fb_info": "FB_info.tsv"}
    if "samples" not in raw:
        raw["samples"] = {"auto": {"raw_dir": "01_raw"}}
    return layout


def _section(raw, key):
    """Fill defaults in the user's own section. The normal parser rejects duplicates."""
    for parent in ("umi", "correction_umi"):
        section = raw.get(parent)
        if isinstance(section, dict) and key in section:
            if not isinstance(section[key], dict):
                raise ConfigError(f"{parent}.{key} must be a mapping")
            return section[key]
    parent = "umi" if isinstance(raw.get("umi"), dict) else "correction_umi"
    if raw.get(parent) is None:
        raw[parent] = {}
    raw[parent][key] = {}
    return raw[parent][key]


def apply_defaults(raw, segments, method, distance):
    """Only enable paired processing on layouts with compatible, adjacent UMIs."""

    opts = raw.get("pi_seq") or {}
    if not _as_bool(opts.get("optimized", True)):
        return "off"
    features = [s for s in segments if s.target == "barcode2"]
    umis = [s for s in segments if s.target == "umi"]
    fb = features[0]
    compatible = (len(features) == 1 and fb.method == "variable" and fb.read == "R2"
                  and len(umis) == 2 and all(u.method == "relative" and u.read == "R2" for u in umis)
                  and umis[0].anchor == fb.name + ".start" and umis[0].offset == -umis[0].length
                  and fb.start == umis[0].length and umis[1].anchor == fb.name + ".end"
                  and umis[1].offset == 0 and fb.downstream_linker_offset in (None, umis[1].length)
                  and fb.linker_search_radius >= 1 and len(fb.downstream_linker or LINKER) >= 8
                  and method == "directional" and distance == 1)
    if not compatible:
        if "optimized" in opts:
            raise ConfigError("pi_seq.optimized requires R2 UMI1 + variable FB + UMI2 with adjacent "
                              "relative UMIs, a linker search radius >= 1 and directional distance 1. "
                              "Use library.layout for the PI-seq template.")
        return "legacy"
    if not fb.downstream_linker or fb.downstream_linker_offset is None:
        segments[segments.index(fb)] = replace(fb, downstream_linker=fb.downstream_linker or LINKER,
                                               downstream_linker_offset=umis[1].length)
    paired = _section(raw, "paired_umi")
    paired.setdefault("consensus", "correct")
    paired.setdefault("r1_anchor", R1_ANCHOR)
    if fb.downstream_linker in (None, LINKER):
        paired.setdefault("extended_linker", LINKER + EXTENSION)
    # An unknown long motif cannot be inferred from a nonstandard short linker.
    paired.setdefault("structure", "filter" if paired.get("extended_linker") else "off")
    consensus = paired["consensus"] not in (False, "off")
    _section(raw, "confidence").setdefault("mode", "apply" if consensus else "off")
    _section(raw, "artifact_merge").setdefault("mode", "conservative")
    return "on"


def init_piseq(out, force):
    """Write a sheet alone, or a small project YAML and its adjacent structure table."""
    direct = out.suffix.lower() in TABLE_SUFFIXES
    if not direct and out.suffix.lower() not in (".yaml", ".yml"):
        raise ConfigError("Use .tsv, .csv, .yaml or .yml for PI-seq init-config")
    table = out if direct else out.with_suffix(".tsv")
    files = [table] if direct else [table, out]
    for file in files:
        if file.exists() and (not force or not file.is_file()):
            raise ConfigError(f"Refusing to overwrite existing path: {file} (use --force for files)")
    out.parent.mkdir(parents=True, exist_ok=True)
    write_template(table)
    if not direct:
        project = table_project(table.resolve())
        workdir = project.get("project", {}).get("workdir", ".")
        panel = project.get("barcode2_annotation", {}).get("fb_info", "FB_info.tsv")
        out.write_text(f"""library:
  type: PI-seq
  layout: {json.dumps(table.name, ensure_ascii=False)}
samples:
  auto:
    raw_dir: 01_raw
barcode2_annotation:
  fb_info: {panel}
project:
  workdir: {workdir}
  output_dir: 02_output
""", encoding="utf-8")
    return files


def describe_coordinates(pbs, fb_lengths, umis):
    positions = "  ".join(f"{s['segment']}[{s['start']}:{s['start'] + s['length']}]" for s in pbs)
    lines = [f"R1 (0-based, end excluded): {positions}"]
    left, right = (s["length"] for s in umis)
    for size in fb_lengths or [None]:
        if size:
            end = left + size
            lines.append(f"R2 ({size} nt FB): UMI1[0:{left}]  FB[{left}:{end}]  UMI2[{end}:{end+right}]")
        else:
            lines.append(f"R2: UMI1({left}) + FB(auto) + UMI2({right})")
    return lines


def preview_table(path):
    sections, motifs = read_layout(path)
    lines = describe_coordinates(sections["barcode1"]["segments"], [], sections["umi"]["segments"])
    for pb in sections["barcode1"]["segments"]:
        if "linker_strategy" in pb:
            lines.append(f"{pb['segment']} linker strategy: {pb['linker_strategy']}")
    lines.append(f"R1_RC anchor: {motifs.get('r1_anchor', R1_ANCHOR)}")
    lines.append(f"R2 linker: {sections['barcode2']['segments'][0]['downstream_linker']}")
    lines.append(f"R2 extended linker: {motifs.get('extended_linker', LINKER + EXTENSION)}")
    return "\n".join(lines)


def describe_config(config):
    """Print effective settings, including explicit overrides and legacy fallbacks."""
    p, a = config.paired_umi, config.artifact_merge
    lines = [f"PI-seq optimized defaults: {config.pi_seq_defaults}"]
    if config.layout_path:
        lines.append(f"Layout: {config.layout_path}")
        pbs = [dict(segment=s.name, start=s.start, length=s.length)
               for s in config.segments if s.target == "barcode1"]
        umis = [dict(length=s.length) for s in config.segments if s.target == "umi"]
        lines += describe_coordinates(pbs, sorted({len(s) for s in config.variable_barcodes}), umis)
        strategies = {s.linker_strategy for s in config.segments if s.target == "barcode1" and "linker" in s.method}
        if strategies:
            lines.append("R1 linker strategy: " + ", ".join(sorted(strategies)))
    if p.enabled:
        lines.append(f"R1_RC anchor: {p.r1_anchor}  R2 extended linker: {p.extended_linker or 'off'}")
    lines.extend([
        f"UMI: {config.umi_method} (distance {config.umi_max_distance})  consensus={p.consensus}  "
        f"structure={p.structure}  confidence={config.confidence.mode}",
        f"Indel: {a.mode}" + (f"  max_indel=1  min_parent_reads={a.min_parent_reads}" if a.enabled else ""),
        f"rmMP: dominant PB reads > {config.pi_seq_dominance_threshold:.6g} of all reads per FB + UMI",
    ])
    return "\n".join(lines)
