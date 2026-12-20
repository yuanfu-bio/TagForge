# PI-seq 单碱基插入、缺失造成的 UMI 假分子

符合[PI-seq 默认布局](piseq-layout.zh-CN.md)时自动采用 `conservative`。下例改成 `audit` 以便只审查 indel 候选。它在 directional 去重后处理 UMI1 和 UMI2 各自的 1 bp 插入或缺失。双端证据可以在 1∶1 时确定归并方向。相同抗体上的多条真实 oligo 仍可能产生多个 UMI。

## 配置

先按[混合长度 FB 和相对 UMI](mixed-fb.zh-CN.md)配置双锚点。白名单也可以只含一种长度。文库需为 `PI-seq`，read 从 UMI1 开始，依次紧接可变长 FB、UMI2 和已知下游 linker。使用两个相邻的相对 UMI 段，分别引用 `FB.start` 和 `FB.end`。搜索范围须覆盖预期 linker 两侧至少各 1 nt。

保留原有样本、PB、FB 和两条 UMI 的 `segments`，将下列设置放进已有 `umi` 节。也支持在 `correction_umi` 下指定一次 `artifact_merge`。

```yaml
umi:
  correction_method: directional
  max_distance: 1
  paired_umi:
    consensus: correct
    r1_anchor: GAGAATTCCA
  artifact_merge:
    mode: audit
    min_parent_reads: 1
    max_child_reads: 1
    max_indel: 1
    require_boundary_evidence: true
    exclude_multi_pb: true
    recover_filtered: false
```

| mode | 对分子表的影响 |
|---|---|
| `off` | 沿用原 directional 和 rmMP，不保存额外证据表 |
| `audit` | 记录每笔候选、可合并或可恢复的数量和未执行原因，保留原计数 |
| `conservative` | 默认。合并通过全部条件的候选，并将新读数送入 rmMP |

示例中的 `r1_anchor` 来自本例文库，应按实际设计设置。若已有 [paired_umi](paired-umi.zh-CN.md) 配置，保留原有参数，避免重复定义。

- 开启 `paired_umi.consensus`（`audit` 或 `correct`）时，省略 `min_parent_reads` 采用 1。显式设置 2、3 或更高值仍有效。旧配置若写有 3，需要改成 1 才能启用 1∶1。双端模块的 `audit` 只观察碱基分歧。是否执行 indel 归并由 `artifact_merge.mode` 单独决定。
- 关闭双端一致性检查时，最低且默认支持数为 3，沿用原来的三类审查。此时不接收短 UMI1。
- 仅允许一次 1 bp 插入或缺失。异常观察限一次，边界检查和跨 PB 保护始终开启。双侧同时变化、额外错配或长度差大于 1 均不在此规则内。

## 如何判定

以 `8 + FB + 8` 为例，先确定全长 FB，使用实测 FB 位置和唯一的下游 linker 确定两段边界。要求 PB 有效、FB 精确且有注释、UMI 均为 ACGT。下表的长度不含 FB。

|异常类型|实测长度|结构证据|在默认 linker 策略下的动作|
|---|---|---|---|
|UMI1 插入|9 + 8|FB 与 linker 均右移 1 nt|合并已有子分子|
|UMI1 缺失|7 + 8|FB 与 linker 均左移 1 nt|找回原来因 UMI1 越界而未计入的 read|
|UMI2 插入|8 + 9|FB 原位，linker 右移 1 nt|合并已有子分子|
|UMI2 缺失|8 + 7|FB 原位，linker 左移 1 nt|合并已有子分子|

1. 对通过常规检查的 reads 做原有 Hamming-1 directional 去重。在同一 PB 和 FB 内，从实测长段枚举删除一个碱基，或从短段枚举补入一个碱基。另一段须完全一致。只接受去重后已存在且唯一的主 UMI。重复碱基造成的多个等价位置只计一次。
2. 原有子分子必须仍独立存在。短 UMI1 用实测的 7 nt 和完整 UMI2 单独留证，不填充、不进入 directional，也不独立建分子。无论哪种情况，主端或异常端的 FB 与 UMI 组合若涉及多个 PB 均跳过。
3. 主端支持只计原位精确 FB、正常 linker 间距且未经双端改写的直接 reads。主端直接支持少于 3 条时，至少一条这样的 read 还要双端一致，UMI 每一位至少一端达到 `umi.confidence.high_q`（默认 Q30）。排除高质量冲突、未解并列、超过一跳的方向性合并。不开启可信度模块时，对这类低支持主分子只接受包含一种原始 UMI 的簇。
4. 对直接支持少于 3 条的候选，以及所有 UMI1 缺失，要求异常 read 的 R1 反向互补后锚点唯一，且从 UMI1 到下游 linker 末端与 R2 逐碱基一致。已有三类在主端支持充足时沿用原来的结构判断。
5. 1∶1 时，由正常结构和异常结构确定方向。所有判定共用合并前快照，同一主分子可接收多个独立候选。归入的 reads 不增加主 UMI 的直接证据票数。执行后核对分子数、总 reads、原始 UMI 数，再按原规则执行 rmMP。

仅共享半段 UMI、编辑距离小或支持度低均不足以触发合并。两条真实分子也可能恰好满足所有条件，尤其在未观察到真实来源分子时。样本抽稀会改变主分子支持度和跨 PB 冲突，不能将预检结果直接外推到完整文库。

## 与 linker 过滤的关系

- `linker_policy: report` 保留原有有效 read 集合。短 UMI1 原因是起点越界，独立于 linker 过滤。满足上述条件时，`conservative` 可将它归到已有主分子，即使 `recover_filtered: false`。上游 QC 仍按原始越界统计。
- `reject_conflicts` 和 `require_match` 会先排除某些 reads。它们的独立证据仍可审查。默认 `recover_filtered: false`，这些 reads 不进入计数。
- 显式设置 `recover_filtered: true` 后，满足上述约束且尚未计入的单次观察可归入已有主分子。只有 `conservative` 实际增加支持读数。此路径单独计为 `recover`，不创建新分子。缺乏边界或 FB 注释的 reads 不会因此被恢复。执行后，分子数等于原分子数减去 `merged`，支持 reads 数等于原有效 reads 数加上 `recovered_reads`。原始 UMI 数也单独对账。

## 输出和复核

| 位置 | 内容 |
|---|---|
| `02_corrected/*.umi_evidence.parquet` | 常规 read 证据及单独保留的短 UMI1 证据，独立于完整条码轨迹。开启功能时需重新执行纠错 |
| `03_molecules/*.umi_artifacts.tsv.gz` | 按结构异常观察列出的明细，包括样本内定位、实测异常段、两端 UMI、直接支持度、跨 PB 数及归属决定 |
| `03_molecules/*.umi_artifacts.json` | 审查总数、异常类别、各决定数量、实际合并及恢复数、rmMP 前对账 |
| `06_report` | quick-test TSV、HTML 以及单样本 HTML、Excel 中的汇总 |

`source_row` 使用从 0 开始的提取分片号和从 1 开始的片内行号，格式为 `分片/行号`。重复 read ID 也能逐条区分。短 UMI1 的 `child_umi` 保留实测 15 nt，`child_reads=0` 表示此前没有独立分子。其余 `child_umi` 沿用原窗口序列。列 `observed` 保留实测异常段，`child_pair_support` 和 `paired_parent_reads` 分别给出异常端双端确认状态、主端高质量双端支持数。查看 `decision` 与 `applied` 两列即可区分建议和实际修改。统计按主拒绝原因互斥归类。

| decision | 含义 |
|---|---|
| `merge` / `recover` | 可合并原单 read 分子 / 可将先前被过滤的观察归给已有主分子 |
| `not_singleton` / `already_clustered` | 低支持端不只一次观察或已有多条支持 / 已被 directional 吸收 |
| `no_parent` / `multiple_parents` | 没有匹配的主分子 / 多个主分子均可解释 |
| `multi_pb` / `insufficient_clean_reads` | 涉及其他 PB / 主分子直接支持不足 |
| `child_unconfirmed` / `weak_parent_evidence` | 异常端缺少双端确认 / 正常端缺少高质量一致证据或存在冲突、歧义或链式归并风险 |
| `filtered_held` | 满足其他条件但未启用被过滤观察的恢复 |

JSON 中的 `eligible_by_type` 和 `one_to_one_candidates` 分别汇总四种类型的合格数量、主分子总支持恰为一次的合格数量。两项都包含 `merge` 和 `recover`。只有 `merged` 和 `recovered_reads` 计入实际改动。

相同库结构与过滤配置下，`audit` 切换到 `conservative` 只需重新计算去重及其下游。quick-test 只在所取前缀内检查，真实归属以整份输入完成后的分子表和明细为准。
