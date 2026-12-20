"""Compile full-length feature tables and bounded windows for anchored UMIs."""
from __future__ import annotations

import csv
from dataclasses import dataclass, replace

from .config import ConfigError


def _rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for i, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if not any(v.strip() for v in row) or row[0].lstrip().startswith("#"):
                continue
            if not row[0].strip():
                raise ConfigError(f"{path}:{i}: empty first column")
            yield f"{path}:{i}", [v.strip() for v in row]


def _dna(seq, where):
    if not seq or set(seq.upper()) - set("ACGT"):
        raise ConfigError(f"{where}: expected a full-length ACGT sequence, got {seq!r}")
    return seq.upper()


def _load_features(config, segment):
    """Do not turn prefixes into IDs, even for legacy panels with a single match."""
    ids, sequences, annotation = {}, set(), {}
    id_col, seq_col, name_col = config.fb_id_column, config.fb_sequence_column, config.fb_name_column
    if segment.whitelist:
        for where, row in _rows(segment.whitelist):
            if row == [id_col, seq_col]:
                continue
            if len(row) not in (1, 2):
                raise ConfigError(f"{where}: expected sequence or ID<TAB>sequence")
            seq = _dna(row[-1], where)
            if seq in sequences or (len(row) == 2 and row[0] in ids):
                raise ConfigError(f"{where}: duplicate full-length barcode or ID")
            sequences.add(seq)
            if len(row) == 2:
                ids[row[0]] = seq
        if not sequences:
            raise ConfigError(f"Empty whitelist: {segment.whitelist}")
    if not config.barcode2_sequence_only:
        columns = None
        seen_ids, names = set(), set()
        for where, row in _rows(config.fb_info):
            if columns is None:
                if {id_col, name_col} <= set(row):
                    if len(row) != len(set(row)) or (len(row) > 2 and seq_col not in row):
                        raise ConfigError(f"{where}: invalid panel header, expected {id_col}, {seq_col}, {name_col}")
                    columns = row
                    continue
                columns = [id_col, seq_col, name_col]
            if len(row) != len(columns):
                raise ConfigError(f"{where}: expected a three-column panel or a header with {id_col}, {name_col}")
            entry = dict(zip(columns, row))
            fid, name = entry[id_col], entry[name_col]
            if not fid or not name or fid in seen_ids or name in names:
                raise ConfigError(f"{where}: use distinct, nonempty FB IDs and feature names for variable FBs")
            if seq_col not in entry and fid not in ids:
                raise ConfigError(f"{where}: cannot resolve {fid} in an ID-to-sequence whitelist")
            seq = _dna(entry[seq_col] if seq_col in entry else ids[fid], where)
            if ids and ids.get(fid) != seq:
                raise ConfigError(f"{where}: {fid} does not match its full whitelist sequence {ids.get(fid)!r}")
            if (segment.whitelist and seq not in sequences) or seq in annotation:
                raise ConfigError(f"{where}: duplicate or non-whitelisted feature sequence {seq}")
            seen_ids.add(fid)
            names.add(name)
            annotation[seq] = name
        if not annotation:
            raise ConfigError(f"Empty annotation: {config.fb_info}")
    if not sequences and not annotation:
        raise ConfigError("Variable barcode2 requires a full whitelist or full-sequence panel")
    config.variable_barcodes = tuple(sorted(sequences or annotation))
    config.variable_annotation = annotation
    return sorted({len(s) for s in config.variable_barcodes})


def _shift_limit(segment):
    c = segment.correction
    return c.max_shift if c.enabled and c.allow_shift else 0


def prepare_layout(config, check_files):
    """Extract enough context for every length and shift. Resolve positions in correct."""
    by_name = {s.name: s for s in config.segments}
    features = [s for s in config.segments if s.target == "barcode2"]
    relative = [s for s in config.segments if s.method == "relative"]
    for u in relative:
        anchor = by_name.get(u.anchor.rsplit(".", 1)[0])
        if (not anchor or anchor.target == "umi" or anchor.read != u.read
                or anchor.method not in {"fixed", "variable"}):
            raise ConfigError(f"{u.name}: anchor must identify a fixed or variable barcode on the same read")
    variable_lengths = []
    for fb in features:
        if fb.method != "variable":
            continue
        if len(features) != 1 or config.pb_cb_enabled:
            raise ConfigError("Variable FB requires a single barcode2 segment in a feature library")
        if not check_files and any(p and not p.is_file() for p in (fb.whitelist, config.fb_info)):
            return
        variable_lengths = _load_features(config, fb)
        extra = _shift_limit(fb)
        gap = fb.downstream_linker_offset
        tail = 0
        if fb.downstream_linker:
            ends = [u.offset + u.length for u in relative if u.anchor == fb.name + ".end" and u.offset >= 0]
            if gap is None:
                if not ends:
                    raise ConfigError("Set downstream_linker_offset when there is no downstream FB.end relative UMI")
                gap = max(ends)
            if ends and gap < max(ends):
                raise ConfigError(f"{fb.name}: downstream_linker_offset overlaps the downstream UMI")
            tail = gap + fb.linker_search_radius + len(fb.downstream_linker)
        window = max(0, fb.start - extra), fb.start + max(variable_lengths) + extra + tail
        by_name[fb.name] = replace(fb, window=window, downstream_linker_offset=gap)
    for u in relative:
        name, side = u.anchor.rsplit(".", 1)
        ref = by_name[name]
        sizes = variable_lengths if ref.method == "variable" else [ref.length]
        starts = [ref.start + u.offset + (length if side == "end" else 0) for length in sizes]
        for start, length in zip(starts, sizes):
            if start < 0 or (start < ref.start + length and start + u.length > ref.start):
                raise ConfigError(f"{u.name}: relative UMI out of bounds or overlapping {name}")
        extra = _shift_limit(ref)
        window = max(0, min(starts) - extra), max(starts) + extra + u.length
        by_name[u.name] = replace(u, start=ref.start, window=window)
    config.segments = list(by_name.values())


def relative_sequence(segment, raw, corrections):
    """Reject truncated windows rather than clipping or wrapping negative indices."""
    name, side = segment.anchor.rsplit(".", 1)
    result = corrections[name]
    if not result.success:
        return ""
    begin = segment.start + result.shift_distance + segment.offset - segment.window[0]
    if side == "end":
        begin += len(result.corrected_sequence)
    if begin < 0 or begin + segment.length > len(raw):
        return ""
    return raw[begin:begin + segment.length]


BOUNDARY_STATES = ("normal", "shifted", "gap_short", "gap_long",
                   "linker_missing", "linker_truncated", "linker_ambiguous")
BOUNDARY_FIELDS = ["boundary_status", "fb_start", "fb_length", "observed_gap",
                   "linker_start", "linker_shift"]


@dataclass(frozen=True)
class BoundaryCheck:
    status: str
    gap: int | None
    rejected: bool

    def trace(self, segment, result):
        """The FB and linker shifts use the same unshifted read coordinates."""
        start = segment.start + result.shift_distance
        length = len(result.corrected_sequence)
        details = {"boundary_status": self.status, "fb_start": str(start), "fb_length": str(length)}
        if self.gap is not None:
            details.update(observed_gap=str(self.gap), linker_start=str(start + length + self.gap),
                           linker_shift=str(result.shift_distance + self.gap - segment.downstream_linker_offset))
        return details


def check_boundary(segment, result):
    """Measure the gap after selecting an FB. Never use an off-position linker to move a UMI."""
    expected = segment.downstream_linker_offset
    radius = segment.linker_search_radius
    linker = segment.downstream_linker
    raw = result.raw_sequence
    end = segment.start - segment.window[0] + result.shift_distance + len(result.corrected_sequence)
    stop = end + expected + radius + len(linker)
    first = raw.find(linker, end + max(0, expected - radius), stop)
    gap = None
    if first < 0:
        status = "linker_truncated" if len(raw) < end + expected + len(linker) else "linker_missing"
    elif raw.find(linker, first + 1, stop) >= 0:
        # Include overlapping occurrences, even if one starts exactly at the expected position.
        status = "linker_ambiguous"
    else:
        gap = first - end
        if gap == expected:
            status = "shifted" if result.shift_distance else "normal"
        else:
            status = "gap_short" if gap < expected else "gap_long"
    rejected = (segment.linker_policy == "reject_conflicts" and
                status in {"gap_short", "gap_long", "linker_ambiguous"}) or (
                segment.linker_policy == "require_match" and status not in {"normal", "shifted"})
    return BoundaryCheck(status, gap, rejected)


def boundary_segment(config):
    return next((s for s in config.segments if s.downstream_linker), None)


def boundary_metrics(config, counts):
    """Report only otherwise eligible reads, so all states sum to the same denominator."""
    fb = boundary_segment(config)
    if fb is None:
        return {}
    states = {name: counts.get("boundary:" + name, 0) for name in BOUNDARY_STATES}
    return {"policy": fb.linker_policy, "expected_gap": fb.downstream_linker_offset,
            "search_radius": fb.linker_search_radius, "examined": sum(states.values()),
            "filtered": counts.get("failure_boundary_invalid", 0), **states,
            **{key[9:]: count for key, count in sorted(counts.items()) if key.startswith("boundary:")}}
