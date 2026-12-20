"""Review residual single-read indels after directional clustering, before rmMP."""
from __future__ import annotations

from pathlib import Path
import tempfile

from .columnar import parquet_files, write_parquet_columns
from .config import ConfigError
from .io_utils import sample_dirs, write_json, write_tsv
from .layout import boundary_segment


EVIDENCE_FIELDS = ["pb", "fb", "umi", "kind", "accepted", "observed", "fb_sequence",
                   "read_id", "source_row", "pair_support", "linker_held"]
EVENTS = ("umi1_insertion", "umi1_deletion", "umi2_insertion", "umi2_deletion")


def validate_layout(config):
    fb = boundary_segment(config)
    umis = [s for s in config.segments if s.target == "umi"]
    if not config.pi_seq_enabled or config.umi_method != "directional" or config.umi_max_distance != 1:
        raise ConfigError("artifact_merge requires PI-seq with directional UMI distance 1")
    if (not fb or len(umis) != 2 or any(u.method != "relative" for u in umis)
            or umis[0].anchor != fb.name + ".start" or umis[0].offset != -umis[0].length
            or fb.start != umis[0].length or umis[1].anchor != fb.name + ".end"
            or umis[1].offset != 0 or fb.downstream_linker_offset != umis[1].length
            or fb.linker_search_radius < 1):
        raise ConfigError("artifact_merge requires UMI1 + variable FB + UMI2 + downstream_linker "
                          "with adjacent relative UMIs and linker_search_radius >= 1")


class Evidence:
    """Per-read evidence, including short UMI1 observations outside valid_reads."""

    def __init__(self, config, part):
        self.fb = boundary_segment(config)
        self.left, self.right = (s for s in config.segments if s.target == "umi")
        self.paired = config.paired_umi.consensus != "off"
        self.part = part
        self.columns = {k: [] for k in EVIDENCE_FIELDS}

    def short_left(self, pb, fb, first_window, right, hit, boundary, row, index):
        """Store exactly L-1 left bases plus R right bases, never a padded UMI."""
        if (hit.shift_distance != -1 or hit.mismatch_distance != 0
                or boundary.status != "shifted" or len(right) != self.right.length):
            return
        prefix = first_window[:self.left.length - 1]
        if len(prefix) != self.left.length - 1 or set(prefix + right) - set("ACGT"):
            return
        self._record(pb, fb, prefix + right, "umi1_deletion", prefix, hit, boundary,
                     row, index, accepted=False)

    def add(self, pb, fb, umi, first_window, hit, boundary, row, index, paired_corrected, support):
        kind = "other"
        observed = ""
        pair = ""
        if hit.mismatch_distance == 0:
            if boundary.status == "normal":
                kind = "paired_corrected" if paired_corrected else "clean"
                if support and support["umi_source"] == "conflict":
                    pair = "conflict"
                elif support and support["umi_high"] == "1":
                    pair = "high"
            elif hit.shift_distance == 1 and boundary.status == "shifted":
                observed = first_window[:self.left.length + 1]
                kind = "umi1_insertion"
            elif hit.shift_distance == 0 and boundary.gap in (self.right.length - 1, self.right.length + 1):
                end = self.fb.start - self.fb.window[0] + len(hit.corrected_sequence)
                observed = hit.raw_sequence[end:end + boundary.gap]
                kind = "umi2_insertion" if boundary.gap > self.right.length else "umi2_deletion"
        if kind in EVENTS and set(observed) - set("ACGT"):
            kind = "other"
        self._record(pb, fb, umi, kind, observed, hit, boundary, row, index, not boundary.rejected, pair)

    def _record(self, pb, fb, umi, kind, observed, hit, boundary, row, index, accepted, pair=""):
        candidate = kind in EVENTS
        if candidate and self.paired:
            # Check the actual insert including the displaced linker on both mates.
            stop = (self.fb.start + hit.shift_distance + len(hit.corrected_sequence)
                    + boundary.gap + len(self.fb.downstream_linker))
            insert = row["r2_bases"][:stop]
            if (row["mate_status"] == "unique" and len(insert) == stop
                    and row["mate_bases"].startswith(insert)):
                pair = "confirmed"
        values = (pb, fb, umi, kind, "yes" if accepted else "no",
                  observed if candidate else "", hit.corrected_sequence if candidate else "",
                  row["read_id"] if candidate else "", f"{self.part}/{index}" if candidate else "",
                  pair, "yes" if boundary.rejected else "no")
        for key, value in zip(EVIDENCE_FIELDS, values):
            self.columns[key].append(value)


def _identifier(name):
    return '"' + name.replace('"', '""') + '"'


def _review(db, config):
    """Query the pre-merge snapshot once. No decision depends on another merge."""
    options = config.artifact_merge
    left, right = (s.length for s in config.segments if s.target == "umi")
    if not set(EVIDENCE_FIELDS) <= set(db.table("evidence").columns):
        raise ConfigError("Missing paired indel evidence. Rerun barcode correction with artifact_merge enabled.")
    db.execute("CREATE TEMP TABLE events AS SELECT * FROM evidence WHERE kind IN (?, ?, ?, ?)", list(EVENTS))
    # A deletion in either UMI has at most 4 * L completions. Insertions have at most
    # L + 1 possible parents. Deduplicate homopolymer alignments by parent UMI.
    db.execute(f"""
        CREATE TEMP TABLE links AS
        WITH variants AS (
            SELECT source_row, pb, fb, umi,
                   CASE WHEN kind = 'umi1_insertion'
                   THEN left(observed, i) || substr(observed, i+2) || substr(umi, {left+1})
                   ELSE left(umi, {left}) || left(observed, i) || substr(observed, i+2) END AS candidate
            FROM events CROSS JOIN range({max(left, right)+1}) AS positions(i)
            WHERE kind IN ('umi1_insertion','umi2_insertion') AND i < length(observed)
            UNION ALL
            SELECT source_row, pb, fb, umi,
                   CASE WHEN kind = 'umi1_deletion'
                   THEN left(observed, i) || base || substr(observed, i+1) || right(umi, {right})
                   ELSE left(umi, {left}) || left(observed, i) || base || substr(observed, i+1) END AS candidate
            FROM events CROSS JOIN range({max(left, right)}) AS positions(i)
            CROSS JOIN (VALUES ('A'), ('C'), ('G'), ('T')) AS bases(base)
            WHERE kind IN ('umi1_deletion','umi2_deletion') AND i <= length(observed)
        )
        SELECT DISTINCT v.source_row, v.fb, m.umi AS parent, m.n AS parent_reads, m.risky AS risky
        FROM variants v JOIN molecules m ON v.pb=m.pb AND v.fb=m.fb AND v.candidate=m.umi
        WHERE v.umi<>m.umi
    """)
    # Count direct exact, unshifted reads for each possible parent. Include
    # held-out observations in the cross-PB veto even if no molecule survived.
    db.execute("""
        CREATE TEMP TABLE support AS
        WITH wanted AS (SELECT fb, umi FROM events UNION SELECT fb, parent FROM links),
        by_pb AS (
            SELECT pb, fb, umi, count(*) AS raw_n, countif(kind='clean' AND accepted='yes') AS clean_n,
                   countif(kind='clean' AND accepted='yes' AND pair_support='high') AS high_n,
                   countif(pair_support='conflict') AS conflicts
            FROM evidence SEMI JOIN wanted USING(fb, umi) GROUP BY pb, fb, umi
        )
        SELECT *, count(*) OVER (PARTITION BY fb, umi) AS pbs FROM by_pb
    """)
    db.execute("""
        CREATE TEMP TABLE decisions AS
        WITH parents AS (
            SELECT source_row, count(*) AS choices, min(parent) AS parent, min(parent_reads) AS parent_reads, bool_or(risky) AS risky
            FROM links GROUP BY source_row
        )
        SELECT e.*, coalesce(p.choices,0) AS choices,
               IF(p.choices=1,p.parent,NULL) AS parent,
               coalesce(m.n,0) AS child_reads, s.raw_n AS child_observations,
               IF(p.choices=1,p.parent_reads,NULL) AS parent_reads,
               t.clean_n AS clean_parent_reads, s.pbs AS child_pbs, t.pbs AS parent_pbs,
               t.high_n AS paired_parent_reads,
               CASE
                   WHEN s.raw_n<>1 THEN 'not_singleton'
                   WHEN e.accepted='yes' AND m.n IS NULL THEN 'already_clustered'
                   WHEN m.n>1 THEN 'not_singleton'
                   WHEN p.choices IS NULL THEN 'no_parent'
                   WHEN p.choices<>1 THEN 'multiple_parents'
                   WHEN s.pbs>1 OR t.pbs>1 THEN 'multi_pb'
                   WHEN t.clean_n IS NULL OR t.clean_n<? THEN 'insufficient_clean_reads'
                   WHEN (t.clean_n<3 OR e.kind='umi1_deletion') AND e.pair_support<>'confirmed'
                       THEN 'child_unconfirmed'
                   WHEN t.clean_n<3 AND (t.high_n=0 OR t.conflicts>0 OR p.risky)
                       THEN 'weak_parent_evidence'
                   WHEN e.linker_held='yes' AND NOT ? THEN 'filtered_held'
                   WHEN e.accepted='no' THEN 'recover'
                   ELSE 'merge'
               END AS decision
        FROM events e
        JOIN support s USING(pb,fb,umi)
        LEFT JOIN molecules m USING(pb,fb,umi)
        LEFT JOIN parents p USING(source_row)
        LEFT JOIN support t ON p.choices=1 AND e.pb=t.pb AND e.fb=t.fb AND p.parent=t.umi
    """, [options.min_parent_reads, options.recover_filtered])
    reasons = dict(db.execute("SELECT decision, count(*) FROM decisions GROUP BY decision").fetchall())
    kinds = dict(db.execute("SELECT kind, count(*) FROM events GROUP BY kind").fetchall())
    eligible = dict(db.execute("""SELECT kind,count(*) FROM decisions
        WHERE decision IN ('merge','recover') GROUP BY kind""").fetchall())
    low, one = db.execute("""SELECT countif(clean_parent_reads<3),countif(parent_reads=1)
        FROM decisions WHERE decision IN ('merge','recover')""").fetchone()
    before, reads, raw = db.execute(
        "SELECT count(*),coalesce(sum(n),0),coalesce(sum(n_raw),0) FROM molecules").fetchone()
    accepted, held = db.execute(
        "SELECT countif(accepted='yes'),countif(accepted='no') FROM evidence").fetchone()
    if reads != (accepted or 0) or sum(reasons.values()) != sum(kinds.values()):
        raise ConfigError("UMI artifact evidence and directional molecule counts disagree")
    apply = options.mode == "conservative"
    merged = reasons.get("merge", 0) if apply else 0
    recovered = reasons.get("recover", 0) if apply else 0
    return {
        "mode": options.mode, "min_parent_reads": options.min_parent_reads,
        "recover_filtered": options.recover_filtered, "events": sum(kinds.values()),
        "event_types": {k: kinds.get(k, 0) for k in EVENTS}, "decisions": reasons,
        "eligible_by_type": {k: eligible.get(k, 0) for k in EVENTS},
        "low_support_candidates": low or 0, "one_to_one_candidates": one or 0,
        "candidates": reasons.get("merge", 0) + reasons.get("recover", 0),
        "merged": merged, "recovered_reads": recovered, "held_out_reads": held or 0,
        "molecules_before": before, "molecules_after": before - merged,
        "reads_before": reads, "reads_after": reads + recovered,
        "raw_umis_before": raw, "raw_umis_after": raw + recovered,
    }


def _write_decisions(db, path, stats):
    cursor = db.execute("""
        SELECT source_row, read_id, pb, fb, fb_sequence, kind, observed, accepted,
               umi AS child_umi, child_reads, child_observations, choices, parent AS parent_umi,
               parent_reads, clean_parent_reads, child_pbs, parent_pbs,
               pair_support AS child_pair_support, paired_parent_reads, linker_held, decision,
               CASE WHEN decision IN ('merge','recover') AND ? THEN 'yes' ELSE 'no' END AS applied
        FROM decisions ORDER BY pb, fb, umi, source_row
    """, [stats["mode"] == "conservative"])
    fields = [column[0] for column in cursor.description]

    def rows():
        while batch := cursor.fetchmany(10000):
            for row in batch:
                yield dict(zip(fields, row))

    write_tsv(path, fields, rows())


def _apply(db, config, source, scratch, fields, stats):
    # Each retained parent receives one read and one distinct raw UMI per
    # action. A recovered observation never had a directional row to remove.
    db.execute("""
        CREATE TEMP TABLE actions AS
        SELECT pb, fb, umi, parent, decision FROM decisions WHERE decision IN ('merge','recover')
    """)
    db.execute("""
        CREATE TEMP VIEW revised AS
        WITH additions AS (SELECT pb, fb, parent AS umi, count(*) AS extra
                           FROM actions GROUP BY pb, fb, parent)
        SELECT m.pb, m.fb, m.umi, m.n+coalesce(a.extra,0) AS n, m.n_raw+coalesce(a.extra,0) AS n_raw
        FROM molecules m ANTI JOIN (SELECT pb, fb, umi FROM actions WHERE decision='merge') d
            USING(pb, fb, umi)
        LEFT JOIN additions a USING(pb, fb, umi)
    """)
    dest = scratch / "revised"
    dest.mkdir()
    cursor = db.execute("SELECT * FROM revised ORDER BY pb, fb, umi")
    part = n = reads = raw = 0
    while rows := cursor.fetchmany(config.chunk_size):
        n += len(rows)
        reads += sum(row[3] for row in rows)
        raw += sum(row[4] for row in rows)
        write_parquet_columns(dest / f"part-{part:08d}.parquet", dict(zip(fields, zip(*rows))), fields,
                              compression=config.parquet_compression, compression_level=config.compression_level)
        part += 1
    if (n, reads, raw) != (stats["molecules_after"], stats["reads_after"], stats["raw_umis_after"]):
        raise ConfigError("UMI artifact merge failed count conservation checks")
    original = scratch / "directional"
    source.rename(original)
    try:
        dest.rename(source)
    except BaseException:
        original.rename(source)
        raise


def _connect(config, scratch):
    import duckdb
    db = duckdb.connect(config={"threads": config.threads, "memory_limit": f"{config.umi_duckdb_memory_mb}MB",
                                "temp_directory": str(scratch / "spill"), "preserve_insertion_order": False})
    return db


def process_artifacts(config, sample, source, fields, choices=None):
    """Shared by the three aggregation backends before the first cross-PB decision."""
    dirs = sample_dirs(config.output_dir, sample)
    evidence = dirs["corrected"] / f"{sample}.umi_evidence.parquet"
    paths = [str(p) for p in parquet_files(evidence)]
    mol_paths = [str(p) for p in parquet_files(source)]
    with tempfile.TemporaryDirectory(dir=dirs["detail"], prefix=".artifacts-") as tmp:
        scratch = Path(tmp)
        with _connect(config, scratch) as db:
            db.read_parquet(paths).create_view("evidence")
            db.read_parquet(mol_paths).create_view("directional")
            db.execute(f"""CREATE TEMP VIEW clusters AS SELECT {_identifier(fields[0])} AS pb,
                        {_identifier(fields[1])} AS fb, corrected_umi AS umi, reads_count AS n,
                        raw_umi_count AS n_raw FROM directional""")
            if choices is not None:
                db.read_parquet([str(p) for p in parquet_files(choices)]).create_view("choices")
                db.execute("""CREATE TEMP VIEW molecules AS
                    SELECT m.*, coalesce(c.risky, m.n_raw>1) AS risky FROM clusters m LEFT JOIN
                    (SELECT pb,fb,chosen AS umi,parent_risk::BOOLEAN AS risky FROM choices WHERE u=chosen) c
                    USING(pb,fb,umi)""")
            else:
                # Without the directional trace, do not promote weak multi-UMI families.
                db.execute("CREATE TEMP VIEW molecules AS SELECT *, n_raw>1 AS risky FROM clusters")
            stats = _review(db, config)
            _write_decisions(db, dirs["detail"] / f"{sample}.umi_artifacts.tsv.gz", stats)
            if stats["merged"] or stats["recovered_reads"]:
                _apply(db, config, source, scratch, fields, stats)
        write_json(dirs["detail"] / f"{sample}.umi_artifacts.json", stats)
    return stats


def preview_artifacts(config, evidence, rows):
    """Run the same eligibility rules on the quick-test prefix, without writing assignments."""
    import pyarrow as pa
    with tempfile.TemporaryDirectory() as tmp, _connect(config, Path(tmp)) as db:
        db.register("evidence", pa.table({k: pa.array(v, type=pa.string()) for k, v in evidence.columns.items()}))
        fields = {"pb": pa.string(), "fb": pa.string(), "umi": pa.string(),
                  "n": pa.int64(), "n_raw": pa.int64(), "risky": pa.bool_()}
        db.register("molecules", pa.table({
            key: pa.array([row[i] for row in rows], type=dtype)
            for i, (key, dtype) in enumerate(fields.items())}))
        return _review(db, config)
