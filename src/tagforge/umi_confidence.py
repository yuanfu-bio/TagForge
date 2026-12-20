"""Evidence-aware PI-seq representatives and post-rmMP confidence annotations."""
from __future__ import annotations

from collections import Counter, defaultdict, deque
from itertools import groupby

from .columnar import ParquetFragmentWriter, parquet_files, write_parquet_columns
from .config import ConfigError
from .io_utils import sample_dirs, write_tsv
from .umi_artifacts import _connect, _identifier

SUPPORT_FIELDS = ["umi_source", "umi_structure", "umi_high", "umi_qmask",
                  "umi_r1_qual", "umi_r2_qual"]
OUTPUTS = ("umi_assignment.parquet", "molecule_confidence.parquet", "molecule_confidence_qc.tsv")
_DECISIONS = ["pb", "fb", "u", "original", "preferred", "chosen", "reason", "ambiguous",
              "possible_pcr", "variable_sites", "votes", "tied", "parent", "hops", "parent_risk"]


def read_support(opts, row, fb, sequence, boundary, decision):
    """No extra vote for a read whose UMI was rewritten by the paired pass."""
    status = decision["paired_status"]
    state = boundary.status
    if decision["early_start"]:
        state = "early_" + decision["structure_status"]
    start = fb.start
    end = start + len(sequence)
    stop = end + fb.downstream_linker_offset
    # Only expose quality strings in canonical coordinates. R1 is already reversed.
    qa = row["mate_qual"][:start] + row["mate_qual"][end:stop] if decision["mate_umi"] else ""
    qb = row["r2_qual"][:start] + row["r2_qual"][end:stop] if boundary.status == "normal" else ""
    mask = ""
    if decision["paired_action"] == "correct":
        kind = "corrected"
    elif status == "agree":
        kind = "agree"
        if len(qa) == len(qb) == len(decision["umi_before"]) and all("!" <= c <= "~" for c in qa + qb):
            threshold = chr(opts.high_q + 33)
            # Agreeing mates provide one vote. A weak end cannot discredit a high-quality agreeing end.
            mask = "".join(str(int(x >= threshold) + int(y >= threshold)) for x, y in zip(qa, qb))
    elif decision["differences"]:
        scores = [map(int, decision[key].split(",")) for key in ("mate_q", "r2_q") if decision[key]]
        kind = ("conflict" if len(scores) == 2 and any(min(a, b) >= opts.high_q for a, b in zip(*scores))
                else "discordant")
    else:
        kind = "unconfirmed"
    return dict(umi_source=kind, umi_structure=state, umi_high="1" if mask and "0" not in mask else "0",
                umi_qmask=mask, umi_r1_qual=qa, umi_r2_qual=qb)


def _paths(root, counts):
    """A deterministic shortest Hamming-1 witness within the original directed family."""
    paths = {root: ("", 0)}
    pending = deque([root])
    while pending and len(paths) < len(counts):
        node = pending.popleft()
        for i in range(len(node)):
            for base in "ACGT":
                child = node[:i] + base + node[i+1:]
                if child in counts and child not in paths and counts[node] >= 2 * counts[child] - 1:
                    paths[child] = (node, paths[node][1] + 1)
                    pending.append(child)
    if len(paths) != len(counts):
        raise ConfigError("Directional family has no valid in-family path from the UMI-tools root")
    return paths


def _rank(original, observations, mode):
    """Rank members of one actual directional family, never neighboring families."""
    total, paired, normal = Counter(), Counter(), Counter()
    masks = defaultdict(Counter)
    conflict = False
    for u, kind, state, mask in observations:
        conflict |= kind == "conflict"
        total[u] += 1
        if kind == "agree":
            paired[u] += 1
            if mask:
                masks[u][mask] += 1
        if state == "normal" and kind != "corrected":
            normal[u] += 1
    sites = [i for i, base in enumerate(original) if any(u[i] != base for u in total)]
    votes = {u: sum(n for mask, n in masks[u].items() if all(mask[i] != "0" for i in sites))
             for u in total}
    strong = sum(any(all(mask[i] == "2" for i in sites) for mask in masks[u]) for u in total)
    # Keep the original root even if the library ever returns a non-maximal root.
    max_reads = max(total.values())
    best = [u for u in total if total[u] == max_reads]
    tied = len(best) > 1
    reason = "abundance"
    if original not in best:
        best, reason = [original], "original_root"
    for key, score in (("paired_agreement", paired), ("site_quality", votes), ("normal_direct", normal)):
        if len(best) == 1:
            break
        maximum = max(score[u] for u in best)
        best = [u for u in best if score[u] == maximum]
        reason = key
    ambiguous = len(best) > 1
    if ambiguous:
        reason = "unresolved_tie"
    preferred = original if original in best else min(best)
    chosen = preferred if mode == "apply" else original
    paths = _paths(original, total)
    parent_risk = conflict or ambiguous or any(hops > 1 for _, hops in paths.values())
    return dict(original=original, preferred=preferred, chosen=chosen, reason=reason, paths=paths,
                parent_risk=parent_risk,
                ambiguous=ambiguous, possible_pcr=strong > 1,
                variable_sites=",".join(map(str, sites)), votes=votes, tied=tied)


def preview_representatives(config, assignments, observations):
    """Use the same evidence rules on the quick-test prefix."""
    families = defaultdict(list)
    risky = set()
    for u, representative in assignments.items():
        families[representative].append(u)
    for root, members in families.items():
        if len(members) < 2:
            continue
        result = _rank(root, ((u, *r) for u in members for r in observations[u]), config.confidence.mode)
        if result["parent_risk"]:
            risky.add(result["chosen"])
        for u in members:
            assignments[u] = result["chosen"]
    return risky


def _view(db, name, source):
    db.read_parquet([str(p) for p in parquet_files(source)]).create_view(name)


def _batches(cursor):
    while batch := cursor.fetchmany(10000):
        yield from batch


def _valid(db, config, sample):
    directory = sample_dirs(config.output_dir, sample)["corrected"]
    _view(db, "input_reads", directory / f"{sample}.valid_reads.parquet")
    if not set(SUPPORT_FIELDS) <= set(db.table("input_reads").columns):
        raise ConfigError("Missing UMI support columns. Rerun barcode correction with confidence enabled.")
    pb, fb, u = map(_identifier, (config.target_name("barcode1"), config.target_name("barcode2") + "_name",
                                   config.target_name("umi")))
    db.execute(f"""CREATE TEMP VIEW observations AS
        SELECT {pb} AS pb, {fb} AS fb, {u} AS u, umi_source, umi_structure, umi_high, umi_qmask
        FROM input_reads""")


def choose_representatives(config, sample, path, fields, scratch):
    """Consume exact membership from all three backends. Only revisit merged groups."""
    b, f = map(_identifier, fields[:2])
    writer = ParquetFragmentWriter(scratch / "choices", _DECISIONS, config.chunk_size,
                                   compression=config.parquet_compression, compression_level=config.compression_level)
    with _connect(config, scratch) as db:
        _valid(db, config, sample)
        _view(db, "clusters", path)
        db.execute(f"""CREATE TEMP TABLE members AS
            SELECT {b} AS pb, {f} AS fb, corrected_umi AS original,
                   unnest(string_split(_umi_members, ',')) AS u
            FROM clusters WHERE raw_umi_count > 1""")
        cursor = db.execute("""SELECT pb,fb,original,u,umi_source,umi_structure,umi_qmask
                    FROM observations JOIN members USING(pb,fb,u) ORDER BY pb,fb,original""")
        for (pb, fb, root), reads in groupby(_batches(cursor), key=lambda x: x[:3]):
            info = _rank(root, (x[3:] for x in reads), config.confidence.mode)
            paths = info.pop("paths")
            for u, votes in info.pop("votes").items():
                parent, hops = paths[u]
                writer.writerow(dict(pb=pb, fb=fb, u=u, votes=votes, parent=parent, hops=hops, **info))
        writer.close()
        _view(db, "choices", scratch / "choices")
        if writer.rows != db.execute("SELECT count(*) FROM members").fetchone()[0]:
            raise ConfigError("Missing directional member support")
        # The published molecule schema stays unchanged. Only the representative can move.
        cursor = db.execute(f"""
            SELECT a.{b},a.{f},coalesce(c.chosen,a.corrected_umi),a.reads_count,a.raw_umi_count
            FROM clusters a LEFT JOIN (SELECT * FROM choices WHERE u=original) c
              ON a.{b}=c.pb AND a.{f}=c.fb AND a.corrected_umi=c.original
            ORDER BY 1,2,3""")
        dest = scratch / "renamed"
        dest.mkdir()
        i = 0
        while True:
            rows = cursor.fetchmany(config.chunk_size)
            if rows or i == 0:
                columns = dict(zip(fields, zip(*rows))) if rows else {k: [] for k in fields}
                write_parquet_columns(dest / f"part-{i:08d}.parquet", columns, fields,
                                      compression=config.parquet_compression, compression_level=config.compression_level)
                i += 1
            if not rows:
                break
    path.rename(scratch / "directional")
    dest.rename(path)


def _exports(db, config, name, path):
    # Staged under the dedup publication. Preserve numeric and boolean field types.
    target = str(path).replace("'", "''")
    codec = config.parquet_compression
    db.execute(f"COPY ({name}) TO '{target}' (FORMAT parquet, COMPRESSION {codec})")


def _assignments(db, config, directory, sample, scratch):
    _valid(db, config, sample)
    _view(db, "choices", scratch / "choices")
    db.execute("CREATE TEMP TABLE edits(pb VARCHAR, fb VARCHAR, u VARCHAR, parent VARCHAR, kind VARCHAR, event VARCHAR)")
    if config.artifact_merge.mode == "conservative":
        # Use only applied indel decisions. A recovered read was absent from valid_reads.
        db.execute("""INSERT INTO edits SELECT pb,fb,child_umi,parent_umi,decision,kind
                    FROM read_csv(?,delim='\t',header=true,all_varchar=true,compression='gzip')
                    WHERE applied='yes'""", [str(directory / f"{sample}.umi_artifacts.tsv.gz")])
    db.execute("""CREATE TEMP TABLE raw AS
        SELECT pb,fb,u,count(*) AS n,
               countif(umi_source<>'corrected') AS direct_reads,
               countif(umi_source='agree') AS paired_agree_reads,
               countif(umi_high='1') AS high_quality_reads,
               countif(umi_source='corrected') AS paired_corrected_reads,
               countif(umi_structure='normal') AS structure_valid_reads,
               countif(umi_source='conflict') AS conflicting_reads,
               countif(umi_structure IN ('gap_short','gap_long','linker_ambiguous','early_confirmed',
                                         'early_unconfirmed','early_conflict')) AS abnormal_reads
        FROM observations GROUP BY pb,fb,u
        UNION ALL SELECT pb,fb,u,1,1,0,0,0,0,0,1 FROM edits WHERE kind='recover'""")
    db.execute("""CREATE TEMP TABLE mapped AS
        WITH selected AS (
          SELECT r.*, coalesce(c.original,r.u) AS directional_umi,
                 coalesce(c.preferred,r.u) AS preferred_umi, coalesce(c.chosen,r.u) AS cluster_umi,
                 coalesce(c.reason,'singleton') AS selection_reason,
                 coalesce(c.ambiguous::BOOLEAN,false) AS representative_ambiguous,
                 coalesce(c.possible_pcr::BOOLEAN,false) AS possible_pcr_variant,
                 coalesce(c.tied::BOOLEAN,false) AS abundance_tie,
                 nullif(c.parent,'') AS directional_parent, coalesce(c.hops::BIGINT,0) AS directional_hops,
                 coalesce(c.variable_sites,'') AS variable_sites, coalesce(c.votes::BIGINT,0) AS site_votes
          FROM raw r LEFT JOIN choices c USING(pb,fb,u)
        )
        SELECT s.*,coalesce(e.parent,s.cluster_umi) AS final_umi, e.kind AS indel_action, e.event AS indel_type,
               hamming(s.u,s.directional_umi) AS directional_distance,
               hamming(s.u,s.cluster_umi) AS representative_distance
        FROM selected s LEFT JOIN edits e ON s.pb=e.pb AND s.fb=e.fb AND s.cluster_umi=e.u""")


def _families(db):
    # Keep counts on the selected raw UMI distinct from evidence inherited through merging.
    db.execute("""CREATE TEMP TABLE families AS
        SELECT pb,fb,final_umi,sum(n)::BIGINT AS reads_count,count(*) AS raw_umi_count,
            sum(direct_reads)::BIGINT AS direct_reads,
            sum(paired_agree_reads)::BIGINT AS paired_agree_reads,
            sum(high_quality_reads)::BIGINT AS high_quality_reads,
            sum(paired_corrected_reads)::BIGINT AS paired_corrected_reads,
            sum(structure_valid_reads)::BIGINT AS structure_valid_reads,
            sum(conflicting_reads)::BIGINT AS conflicting_reads,
            sum(abnormal_reads)::BIGINT AS abnormal_reads,
            max(n) FILTER (WHERE u=final_umi) AS representative_reads,
            max(paired_agree_reads) FILTER (WHERE u=final_umi) AS rep_agree_reads,
            max(high_quality_reads) FILTER (WHERE u=final_umi) AS rep_high_quality_reads,
            max(structure_valid_reads) FILTER (WHERE u=final_umi) AS rep_normal_reads,
            max(direct_reads) FILTER (WHERE u=final_umi) AS rep_direct_reads,
            max(conflicting_reads) FILTER (WHERE u=final_umi) AS rep_conflicts,
            max(abnormal_reads) FILTER (WHERE u=final_umi) AS rep_abnormal,
            max(directional_umi) FILTER (WHERE u=final_umi) AS directional_umi,
            max(preferred_umi) FILTER (WHERE u=final_umi) AS preferred_umi,
            max(selection_reason) FILTER (WHERE u=final_umi) AS selection_reason,
            bool_or(abundance_tie) AS abundance_tie,
            bool_or(representative_ambiguous) AS representative_ambiguous,
            bool_or(possible_pcr_variant) AS possible_pcr_variant,
            bool_or(indel_action IS NOT NULL) AS indel_merged,
            countif(indel_action='recover')::BIGINT AS recovered_reads,
            bool_or(directional_hops>1) AS transitive_merge,
            max(directional_hops) AS max_directional_hops,
            max(directional_distance) AS max_directional_distance,
            max(representative_distance) AS max_representative_distance
        FROM mapped GROUP BY pb,fb,final_umi""")
    db.execute("""CREATE TEMP VIEW graded AS
        WITH scores AS (
          SELECT *, directional_umi<>final_umi AS representative_changed,
            paired_corrected_reads>0 AS paired_corrected,
            structure_valid_reads<reads_count AS structure_uncertain,
            CASE
              WHEN rep_abnormal=representative_reads THEN 'D'
              WHEN rep_conflicts>0 AND rep_agree_reads=0 THEN 'D'
              WHEN rep_agree_reads>=2 AND rep_conflicts=0 AND rep_abnormal=0 THEN 'A'
              WHEN rep_high_quality_reads>=1 OR
                   (rep_agree_reads>=1 AND rep_direct_reads>=2 AND rep_normal_reads=representative_reads)
              THEN 'B' ELSE 'C' END AS sequence_grade
          FROM families
        )
        SELECT *,
          CASE WHEN representative_ambiguous THEN 'D'
               WHEN transitive_merge AND sequence_grade IN ('A','B') THEN 'C'
               ELSE sequence_grade END AS confidence_grade
        FROM scores""")


def finalize_confidence(config, sample, source, fields, scratch):
    """Reconcile every directional member, including indel actions, against both molecule tables."""
    directory = source.parent
    b, f = map(_identifier, fields[:2])
    with _connect(config, scratch) as db:
        _assignments(db, config, directory, sample, scratch)
        _families(db)
        _view(db, "before_mp", source)
        _view(db, "after_mp", directory / f"{sample}.molecule_detail.rmMP.parquet")
        db.execute(f"""CREATE TEMP VIEW kept AS SELECT {b} AS pb,{f} AS fb,corrected_umi AS final_umi
                    FROM after_mp""")
        errors = db.execute(f"""SELECT count(*) FROM families a FULL JOIN before_mp b
              ON a.pb=b.{b} AND a.fb=b.{f} AND a.final_umi=b.corrected_umi
              WHERE a.representative_reads IS NULL OR b.corrected_umi IS NULL OR
                    a.reads_count<>b.reads_count OR a.raw_umi_count<>b.raw_umi_count""").fetchone()[0]
        if errors:
            raise ConfigError(f"UMI assignment reconciliation failed for {errors} directional families")
        _exports(db, config, f"""SELECT m.pb AS {b},m.fb AS {f},m.u AS raw_umi,m.n AS reads_count,
              m.* EXCLUDE(pb,fb,u,n,final_umi),m.final_umi AS corrected_umi,
              k.final_umi IS NOT NULL AS retained,
              CASE WHEN indel_action IS NOT NULL THEN indel_action
                   WHEN u=cluster_umi THEN 'representative'
                   WHEN directional_hops>1 THEN 'transitive' ELSE 'directional' END AS assignment
              FROM mapped m LEFT JOIN kept k USING(pb,fb,final_umi) ORDER BY 1,2,3""",
                 directory / f"{sample}.{OUTPUTS[0]}")
        db.execute("CREATE TEMP VIEW final AS SELECT * FROM graded SEMI JOIN kept USING(pb,fb,final_umi)")
        _exports(db, config, f"""SELECT pb AS {b},fb AS {f},final_umi AS corrected_umi,
                 * EXCLUDE(pb,fb,final_umi) FROM final ORDER BY 1,2,3""", directory / f"{sample}.{OUTPUTS[1]}")
        qc = {"mode": config.confidence.mode, "high_q": config.confidence.high_q}
        for scope, table in (("before_rmMP", "families"), ("retained", "final")):
            values = db.execute(f"""SELECT count(*),countif(abundance_tie),
                   countif(preferred_umi<>directional_umi),countif(final_umi<>directional_umi),
                   countif(representative_ambiguous),countif(possible_pcr_variant),countif(transitive_merge),
                   countif(indel_merged) FROM {table}""").fetchone()
            for key, value in zip(("molecules","ties","proposed","changed","ambiguous","possible_pcr",
                                   "transitive","indel_merged"), values):
                qc[f"{scope}_{key}"] = value or 0
        grades = dict(db.execute("SELECT confidence_grade,count(*) FROM final GROUP BY 1").fetchall())
        qc.update({f"grade_{g}": grades.get(g, 0) for g in "ABCD"})
        if sum(grades.values()) != db.execute("SELECT count(*) FROM kept").fetchone()[0]:
            raise ConfigError("UMI grades disagree with retained molecule count")
        write_tsv(directory / f"{sample}.{OUTPUTS[2]}", ["metric", "value"],
                  ({"metric": k, "value": v} for k, v in qc.items()))
    return qc
