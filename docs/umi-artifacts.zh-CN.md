# PI-seq 单碱基插入、缺失造成的 UMI 假分子

此功能默认关闭。首次使用建议先运行 `audit`，检查每个样本的候选与冲突，再决定是否在单独目录启用 `conservative`。它用于审查原有 directional 去重后仍独立存在的、具有结构证据的单 read 分子。相同抗体上的多条真实 oligo 仍可能产生多个 UMI。

## 配置

先按[混合长度 FB 和相对 UMI](mixed-fb.zh-CN.md)配置双锚点。白名单也可以只含一种长度。文库需为 `PI-seq`，read 从 UMI1 开始，依次紧接可变长 FB、UMI2 和已知下游 linker。使用两个相邻的相对 UMI 段，分别引用 `FB.start` 和 `FB.end`。搜索范围须覆盖预期 linker 两侧至少各 1 nt。

保留原有样本、PB、FB 和两条 UMI 的 `segments`，将下列设置放进已有 `umi` 节。也支持在 `correction_umi` 下指定一次 `artifact_merge`。

```yaml
umi:
  correction_method: directional
  max_distance: 1
  artifact_merge:
    mode: audit
    min_parent_reads: 3
    max_child_reads: 1
    max_indel: 1
    require_boundary_evidence: true
    exclude_multi_pb: true
    recover_filtered: false
```

| mode | 对分子表的影响 |
|---|---|
| `off` | 默认。沿用原 directional 和 rmMP，不保存额外证据表 |
| `audit` | 记录每笔候选、可合并或可恢复的数量和未执行原因，保留原计数 |
| `conservative` | 合并通过全部条件的候选，并将新读数送入 rmMP |

`min_parent_reads` 可以调高，最低为 3。第一版将低支持端限制在 1 条 read，只允许 1 个碱基的插入或缺失，始终检查两端证据并排除跨 PB 冲突。配置中可以省略这些默认参数。

## 如何判定

1. 通过条码、注释、UMI 基本检查后，保留按完整 FB 识别的边界信息。只有 FB 序列精确、linker 唯一且只有一个片段长度异常 1 nt 的观察进入审查。其余一段 UMI 必须完全相同。
2. 若 FB 和 linker 同时右移 1 nt，取从 read 起点到 FB 前的完整前缀。若 FB 位置正常，取从 FB 末端到实测 linker 的完整区间。以 8+FB+8 为例，分别审查 9+8、8+7 和 8+9。缺失首端碱基、混合移位、比对到多个 linker 或异常段含非 ACGT 的记录无法触发合并。序列长度异常只能提示可能发生 indel。
3. 对有效 reads 执行原有 Hamming 距离 1 的 directional 聚类。随后从全样本未做 rmMP 的分子表中，按同一个 PB 和独立 FB 身份匹配能够解释实测序列的主分子。程序从长一位的实测片段枚举去掉一位的可能性，或从短一位的片段枚举补入一位的可能性。只接受唯一、已存在的主分子。多个位置产生同一条主 UMI 时只计一次。
4. 低支持端必须只有一次原始观察，且聚类后仍是单 read 分子。主 UMI 必须有至少 3 条直接匹配、FB 和 linker 均在预期位置的 reads。聚类时吸收的近邻不增加这个支持度。低支持端和主分子的任一 FB+UMI 在另一个 PB 出现时跳过，检查范围包含被 linker 策略暂时排除的观察。
5. 全部候选使用同一份合并前快照，允许多个独立单 read 归到同一主分子。不会将新合并的读数用于后续判定。归并后校验分子数、总 reads 和原始 UMI 数，再执行原有 rmMP。

仅共享半段 UMI、编辑距离小或支持度低均不足以触发合并。两条真实分子也可能恰好满足所有条件，尤其在未观察到真实来源分子时。样本抽稀会改变主分子支持度和跨 PB 冲突，不能将预检结果直接外推到完整文库。

## 与 linker 过滤的关系

- `linker_policy: report` 保持原有 read 集合，便于单独观察合并带来的变化。
- `reject_conflicts` 和 `require_match` 会先排除某些 reads。它们的独立证据仍可审查。默认 `recover_filtered: false`，这些 reads 不进入计数。
- 显式设置 `recover_filtered: true` 后，满足上述约束且尚未计入的单次观察可归入已有主分子。只有 `conservative` 实际增加支持读数。此路径单独计为 `recover`，不创建新分子。缺乏边界或 FB 注释的 reads 不会因此被恢复。执行后，分子数等于原分子数减去 `merged`，支持 reads 数等于原有效 reads 数加上 `recovered_reads`。原始 UMI 数也单独对账。

## 输出和复核

| 位置 | 内容 |
|---|---|
| `02_corrected/*.umi_evidence.parquet` | 每条通过基本检查的 read 的证据，独立于完整条码轨迹。开启功能时需重新执行纠错 |
| `03_molecules/*.umi_artifacts.tsv.gz` | 按结构异常观察列出的明细，包括样本内定位、实测异常段、两端 UMI、直接支持度、跨 PB 数及归属决定 |
| `03_molecules/*.umi_artifacts.json` | 审查总数、异常类别、各决定数量、实际合并及恢复数、rmMP 前对账 |
| `06_report` | quick-test TSV、HTML 以及单样本 HTML、Excel 中的汇总 |

`source_row` 使用从 0 开始的提取分片号和从 1 开始的片内行号，格式为 `分片/行号`。重复 read ID 也能逐条区分。`child_umi` 是原提取窗口得到的序列，`observed` 是实测异常片段。查看 `decision` 与 `applied` 两列即可区分建议和实际修改。统计按主拒绝原因互斥归类。

| decision | 含义 |
|---|---|
| `merge` / `recover` | 可合并原单 read 分子 / 可将先前被过滤的观察归给已有主分子 |
| `not_singleton` / `already_clustered` | 低支持端不只一次观察或已有多条支持 / 已被 directional 吸收 |
| `no_parent` / `multiple_parents` | 没有匹配的主分子 / 多个主分子均可解释 |
| `multi_pb` / `insufficient_clean_reads` | 涉及其他 PB / 主分子直接支持不足 |
| `filtered_held` | 满足其他条件但未启用被过滤观察的恢复 |

相同库结构与过滤配置下，`audit` 切换到 `conservative` 只需重新计算去重及其下游。quick-test 只在所取前缀内检查，真实归属以整份输入完成后的分子表和明细为准。
