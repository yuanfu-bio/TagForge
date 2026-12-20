# PI-seq 代表 UMI 选择与分子可信度

这组功能用于[全长混合 FB 和相对 UMI 布局](mixed-fb.zh-CN.md)。它使用[双端 UMI 检查](paired-umi.zh-CN.md)保留的重叠序列和碱基质量，给每个 PB × FB × UMI 的归并过程留下记录。可信度描述测序证据和分组歧义。等级没有经过准确率校准，不能推断抗体数或真实邻近。

## 覆盖默认值

适配[PI-seq 默认布局](piseq-layout.zh-CN.md)时自动应用推荐代表并分级。下例将此模块改为审查模式。

在已有 PI-seq 配置的 `umi` 下加入 `confidence`。保留原有的 `segments`、`paired_umi` 和其他配置。要求双端检查 `consensus` 为 `audit` 或 `correct`、`correction_method` 为 `directional`、`max_distance` 为 1。双端锚点须适配文库。也可以把这一段放在 `correction_umi` 下，只能配置一次。

```yaml
umi:
  confidence:
    mode: audit
    high_q: 30
```

|模式|行为|
|---|---|
|`off`|沿用现有流程和输出架构。|
|`audit`|计算推荐代表、记录证据，按原代表运行后续步骤并分级。|
|`apply`（默认）|采用推荐代表，再运行可选的[保守 indel 合并](umi-artifacts.zh-CN.md)、rmMP 和分级。|

`high_q` 接受 Phred 1–93，默认 30。初次启用或修改质量门槛需要重新运行 `correct` 及下游步骤。开启断点续跑时，使用 `tagforge run --config config.yaml` 即可按需更新。仅切换 `audit` 和 `apply` 时可复用纠错结果，从 `dedup` 重算。快速测试使用相同的选择规则，完整分级见正式运行结果。

## 低丰度 UMI 的处理

1. 在每个 PB × FB 内沿用 UMI-tools directional 的原始成员分组。相距一位的候选边要求父节点 reads ≥ 2 × 子节点 reads − 1。1 对 1 可以合并，2 对 1 保留较多 reads 的 UMI，孤立的 2 对 2 保留两个分子。不会基于半段相同或共享 PB 就额外合并。
2. 仅当簇内最高 reads 数并列时，依次比较各候选的原始双端完全一致数、差异位点高质量支持数、结构正常且未经双端改写的直接支持数。差异位点取簇内所有变化位置。计入质量支持的一个 read pair 必须先在整条 UMI 上一致，且每个差异位点至少一端达到 `high_q`。每对最多计一次。双端纠错得到的 read 参与丰度统计，不提供原始一致票或直接票。
3. 仍并列时标记 `representative_ambiguous`。原代表若在最高分候选中则保留，否则取最高分候选中字典序最小的 UMI。候选只来自实际观测。多个不同 UMI 分别有双端一致、且差异位置两端均达质量门槛的支持时标记 `possible_pcr_variant`。这也可能来自独立分子，单凭标记不拆分或删除。
4. 使用原始根节点重建簇内一条最短合法路径。相同长度的路径按位点和碱基顺序确定。这用于核查合并条件，不能还原真实 PCR 历史。更换代表不会改变这条路径或原簇成员。后续 indel 与 rmMP 的判定规则不变，输入的代表序列改变可能影响保留量。

## 分级

先以最终代表 UMI 自身的 reads 评定 `sequence_grade`，只在对应条件满足时采用该级。附属 UMI 合并增加总 reads，不能替代表提供一致票。

|判断顺序|代表 UMI 的证据|
|---|---|
|D|所有支持都有明确结构异常，或存在双端高质量冲突且无双端一致支持。|
|A|至少两对 reads 双端一致，且没有高质量冲突或明确结构异常。|
|B|至少一对 reads 双端一致且每个 UMI 位点至少一端达到质量门槛，或至少一对一致、至少两对直接支持且代表的所有 reads 结构正常。|
|C|其余情况，包括单条 read 且没有足够重叠证据。|

明确结构异常包括短或长间隔、linker 命中歧义和过早出现长固定序列。单纯缺失重叠信息不等同于异常。高质量冲突指同一差异位点两端均达到质量门槛且读到不同的碱基。

再给出最终 `confidence_grade`。任一并入的簇有未解决的并列时记 D。其余存在多步 directional 合并的分子至多为 C。其他沿用序列等级。分级后保留所有通过 rmMP 的分子。A 或 B 仍可能含有扩增误差，D 也可能包含真实分子。多个具有相同真实来源的 reads 并不独立。

## 输出与复核

原 `molecule_detail.parquet` 和 `molecule_detail.rmMP.parquet` 保留五列。开启时，`02_corrected/*.valid_reads.parquet` 增加证据来源、结构、质量掩码和对齐到 UMI 坐标的两端质量字段。缺少可靠窗口时相应证据留空。证据随原始记录传递，允许 read ID 重复。

`03_molecules/` 新增三个按样本命名的文件。

|后缀|用途|
|---|---|
|`.umi_assignment.parquet`|每行一个进入 directional 的 PB × FB × raw_umi，另含可选的 indel 找回记录。按顺序追踪 `directional_umi`（原代表）、`preferred_umi`（推荐）、`cluster_umi`（实际使用）、`corrected_umi`（indel 后）和 `retained`（rmMP 后）。`raw_umi` 已经过上游双端处理。|
|`.molecule_confidence.parquet`|与 rmMP 后五列表按 PB、FB 名和 corrected_umi 一一对应。含两种等级、原始支持计数、代表支持计数（`rep_*`）、更换标记、歧义、链式合并和可能的扩增变体。|
|`.molecule_confidence_qc.tsv`|rmMP 前后并列数、推荐数、更换数、歧义数、变体数、链式合并数和最终等级计数。HTML 和 Excel 报告同步汇总。|

`indel_type` 记录四种 1 bp 变化，`indel_action` 区分合并与找回。找回的 UMI1 缺失记录保留实测短序列（8 + FB + 8 的设计中为 15 nt），仅最终 `corrected_umi` 指向已有全长主分子。分子表的 `recovered_reads` 统计找回数。归入的支持不增加主 UMI 的 `rep_*` 票数。

`directional_parent`、`directional_hops` 从原代表计算。`representative_distance` 为到实际使用的簇代表的 Hamming 距离。`variable_sites` 从 0 编号，按 UMI1 拼接 UMI2 计。`site_votes` 只用于有多个原始 UMI 的簇。单个原始 UMI 的簇用 `selection_reason=singleton`，它可以有多条 reads。

例如对启用后的结果做敏感性分析，可用 DuckDB 查询。筛选在 rmMP 后进行，不重新分配 PB。若下游需要 binary 矩阵，先选分子，再按 PB × FB 去重并重新判断 PB 是否检出至少两种不同的 FB。

```sql
SELECT PB, FB_name, corrected_umi, reads_count, raw_umi_count
FROM read_parquet('03_molecules/*.molecule_confidence.parquet')
WHERE confidence_grade IN ('A', 'B', 'C')
```
