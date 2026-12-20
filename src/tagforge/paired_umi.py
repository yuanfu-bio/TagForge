"""Read-pair evidence for variable FB libraries, before directional clustering."""
from __future__ import annotations

from dataclasses import dataclass

from .config import ConfigError
from .layout import boundary_segment

WINDOW_FIELDS = ["mate_status", "mate_bases", "mate_qual", "r2_bases", "r2_qual"]
DETAIL_FIELDS = ["paired_status", "structure_status", "early_start", "umi_before", "mate_umi",
                 "differences", "mate_q", "r2_q", "paired_action"]
EVENT_FIELDS = ["source_row", "read_id", "pb", "fb", "fb_sequence", *DETAIL_FIELDS]
_RC = str.maketrans("ACGT", "TGCA")


def validate_layout(config):
    fb = boundary_segment(config)
    u = [s for s in config.segments if s.target == "umi"]
    if (not config.pi_seq_enabled or fb is None or fb.read != "R2" or fb.method != "variable"
            or len(u) != 2 or any(x.method != "relative" for x in u)
            or u[0].anchor != fb.name + ".start" or u[0].offset != -u[0].length
            or fb.start != u[0].length or u[1].anchor != fb.name + ".end" or u[1].offset != 0
            or fb.downstream_linker_offset != u[1].length):
        raise ConfigError("paired_umi requires PI-seq R2 with adjacent relative UMI1, variable FB, "
                          "UMI2 and downstream_linker")
    opts = config.paired_umi
    if len(fb.downstream_linker) < 8 or set(fb.downstream_linker) - set("ACGT"):
        raise ConfigError("paired_umi requires an ACGT downstream_linker of at least 8 bases")
    if opts.structure != "off" and not opts.extended_linker.startswith(fb.downstream_linker):
        raise ConfigError("paired_umi.extended_linker must start with downstream_linker")


@dataclass(frozen=True)
class Windows:
    anchor: str
    width: int

    def extract(self, read):
        # Anchor upstream of UMI1 in reverse-complemented R1, never by read ID.
        rc = read.r1_seq.translate(_RC)[::-1]
        start = rc.find(self.anchor)
        status = "missing" if start < 0 else (
            "ambiguous" if rc.find(self.anchor, start + 1) >= 0 else "unique")
        left = start + len(self.anchor)
        right = left + self.width
        return {
            "mate_status": status,
            "mate_bases": rc[left:right] if status == "unique" else "",
            "mate_qual": read.r1_qual[::-1][left:right] if status == "unique" else "",
            "r2_bases": read.r2_seq[:self.width],
            "r2_qual": read.r2_qual[:self.width],
        }


def extraction_windows(config):
    if not config.paired_umi.enabled:
        return None
    fb = boundary_segment(config)
    # Include the longest allowed shifted insert and the complete long motif.
    extra = max(0, len(config.paired_umi.extended_linker) - len(fb.downstream_linker))
    return Windows(config.paired_umi.r1_anchor, fb.window[1] + extra)


def _structure(opts, row, expected, linker):
    """Only a unique, concordant, markedly early long motif can exclude a read."""
    if opts.structure == "off":
        return "off", ""
    b = row["r2_bases"]
    motif = opts.extended_linker
    pos = b.find(motif)
    if pos < 0:
        return "no_extended_match", ""
    if pos > expected - opts.min_loss:
        return "no_early_match", ""
    if b.find(motif, pos + 1) >= 0 or b.startswith(linker, expected):
        return "conflict", str(pos)
    a = row["mate_bases"]
    stop = pos + len(motif)
    if (a[:stop] != b[:stop] or set(b[:stop]) - set("ACGT")
            or a.find(motif, pos + 1) >= 0 or a.startswith(linker, expected)):
        return "unconfirmed", str(pos)
    return "confirmed", str(pos)


def _consensus(opts, row, umi, fb, hit, boundary, expected, detail):
    if opts.consensus == "off":
        return "off"
    if hit.mismatch_distance or hit.shift_distance or boundary.status != "normal":
        return "r2_unconfirmed"
    if row["mate_status"] != "unique":
        return "anchor_" + row["mate_status"]
    seq = row["mate_bases"]
    start = fb.start
    end = start + len(hit.corrected_sequence)
    linker = fb.downstream_linker
    if len(seq) < expected + len(linker):
        return "incomplete_overlap"
    if (seq[start:end] != hit.corrected_sequence or not seq.startswith(linker, expected)
            or seq.find(linker) != expected or seq.find(linker, expected + 1) >= 0):
        return "mate_unconfirmed"
    mate = seq[:start] + seq[end:expected]
    if set(mate) - set("ACGT"):
        return "mate_invalid"
    detail["mate_umi"] = mate
    if mate == umi:
        return "agree"
    diff = [i for i, (a, b) in enumerate(zip(mate, umi)) if a != b]
    detail["differences"] = ",".join(str(i) for i in diff)
    scores = []
    for name, key in (("mate_qual", "mate_q"), ("r2_qual", "r2_q")):
        raw = row[name]
        q = raw[:start] + raw[end:expected]
        if len(q) != len(umi):
            return "quality_missing"
        values = [ord(q[i]) - 33 for i in diff]
        if min(values) < 0 or max(values) > 93:
            return "quality_missing"
        scores.append(values)
        detail[key] = ",".join(map(str, values))
    if len(diff) > opts.max_differences:
        return "too_many_differences"
    # Require the entire observed mate. Never manufacture a hybrid UMI.
    if min(scores[0]) >= opts.min_r1_q and max(scores[1]) <= opts.max_r2_q:
        return "candidate"
    return "quality_held"


def check_pair(config, row, hit, boundary, umi, summary):
    """Invoked only for reads passing ordinary eligibility and linker policy."""
    opts = config.paired_umi
    fb = boundary_segment(config)
    expected = fb.start + hit.shift_distance + len(hit.corrected_sequence) + fb.downstream_linker_offset
    detail = dict.fromkeys(DETAIL_FIELDS, "")
    detail["umi_before"] = umi
    structure, pos = _structure(opts, row, expected, fb.downstream_linker)
    detail["structure_status"], detail["early_start"] = structure, pos
    status = _consensus(opts, row, umi, fb, hit, boundary, expected, detail)
    detail["paired_status"] = status
    action = "keep"
    if structure == "confirmed" and opts.structure == "filter":
        action = "filter"
    elif status == "candidate" and opts.consensus == "correct" and not pos:
        action = "correct"
    detail["paired_action"] = action
    if detail["differences"] or pos:
        summary["paired:events"] += 1
    summary["paired:examined"] += 1
    summary["paired:structure_" + structure] += 1
    summary["paired:consensus_" + status] += 1
    summary["paired:action_" + action] += 1
    if action == "correct":
        summary["paired:corrected_bases"] += 1 + detail["differences"].count(",")
    return detail


def paired_metrics(config, counts):
    if not config.paired_umi.enabled:
        return {}
    opts = config.paired_umi
    return {"consensus": opts.consensus, "structure": opts.structure,
            "min_r1_q": opts.min_r1_q, "max_r2_q": opts.max_r2_q,
            "max_differences": opts.max_differences, "min_loss": opts.min_loss,
            **{k: 0 for k in ("examined", "action_correct", "action_filter", "action_keep",
                              "corrected_bases", "consensus_candidate", "structure_confirmed")},
            **{k[7:]: n for k, n in sorted(counts.items()) if k.startswith("paired:")}}


class PairEvents:
    """Sparse audit. A fragment/row key also handles repeated FASTQ names."""

    def __init__(self, part):
        self.part = part
        self.columns = {key: [] for key in EVENT_FIELDS}

    def add(self, index, read_id, pb, fb, sequence, detail):
        if not detail["differences"] and not detail["early_start"]:
            return
        event = dict(source_row=f"{self.part}/{index}", read_id=read_id, pb=pb, fb=fb,
                     fb_sequence=sequence, **detail)
        for key in EVENT_FIELDS:
            self.columns[key].append(event[key])


def write_molecule_qc(config, sample, directory):
    """Count each retained molecule once. A frequent half-UMI alone cannot exclude it."""
    import tempfile
    from pathlib import Path

    from .columnar import parquet_files
    from .io_utils import write_tsv
    from .umi_artifacts import _connect, _identifier

    source = directory / f"{sample}.molecule_detail.rmMP.parquet"
    feature = _identifier(config.target_name("barcode2") + "_name")
    rows = []
    with tempfile.TemporaryDirectory(dir=directory, prefix=".umi-qc-") as tmp, _connect(config, Path(tmp)) as db:
        db.read_parquet([str(p) for p in parquet_files(source)]).create_view("retained")
        start = 1
        for segment in (s for s in config.segments if s.target == "umi"):
            width = segment.length
            db.execute(f"""
                CREATE OR REPLACE TEMP TABLE freq AS
                SELECT {feature} AS fb, substr(corrected_umi,{start},{width}) AS seq, count(*) AS n
                FROM retained GROUP BY 1, 2
            """)
            top = db.execute("""
                SELECT fb, sum(n), count(*), min(seq) FILTER(WHERE rank_n = 1), max(n)
                FROM (SELECT *, rank() OVER (PARTITION BY fb ORDER BY n DESC) AS rank_n FROM freq)
                GROUP BY fb ORDER BY fb
            """).fetchall()
            bases = db.execute(f"""
                SELECT fb, i, sum(n) FILTER (WHERE substr(seq,i,1)='A'),
                       sum(n) FILTER (WHERE substr(seq,i,1)='C'),
                       sum(n) FILTER (WHERE substr(seq,i,1)='G'),
                       sum(n) FILTER (WHERE substr(seq,i,1)='T')
                FROM freq CROSS JOIN range(1,{width+1}) AS pos(i) GROUP BY fb, i
            """).fetchall()
            by_pos = {(fb, i): counts for fb, i, *counts in bases}
            for fb, total, distinct, seq, n in top:
                for i in range(1, width + 1):
                    counts = [v or 0 for v in by_pos[fb, i]]
                    if sum(counts) != total:
                        raise ConfigError("Unexpected base in retained UMI")
                    rows.append(dict(fb=fb, segment=segment.name, position=i, molecules=total,
                                     distinct_sequences=distinct, top_sequence=seq, top_count=n,
                                     top_fraction=n / total, **dict(zip("ACGT", counts))))
            start += width
    fields = ["fb", "segment", "position", "molecules", "distinct_sequences",
              "top_sequence", "top_count", "top_fraction", *"ACGT"]
    write_tsv(directory / f"{sample}.umi_composition.tsv", fields, rows)
