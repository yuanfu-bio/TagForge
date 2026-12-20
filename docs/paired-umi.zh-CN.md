# PI-seq 双端 UMI 纠错与异常结构检查

此功能在完成 PB、FB 识别及原有 linker 策略检查后、UMI 聚类前运行。适用于 R2 从 UMI1 起始、全长可变 FB 与两个相对位置 UMI 相邻、UMI2 后接已知固定序列的 PI-seq 文库。先按[混合长度 FB 配置](mixed-fb.zh-CN.md)设置文库结构。两端不需要等长。

## 配置

符合[PI-seq 默认布局](piseq-layout.zh-CN.md)时自动执行纠错和结构过滤。下例把两项改为审查模式。把 `paired_umi` 添加到已有的 `umi` 节，保留原有 `segments` 和纠错设置。也可以在 `correction_umi` 中配置一次。序列须按文库核对。

```yaml
umi:
  paired_umi:
    consensus: audit
    structure: audit
    r1_anchor: GAGAATTCCA
    extended_linker: GAAGTCACCCATATAAGAAA
    min_r1_q: 30
    max_r2_q: 19
    max_differences: 3
    min_loss: 4
```

| 参数 | 可选值与含义 |
|---|---|
| `consensus` | `correct` 默认执行双端纠错，`audit` 只报告，`off` 关闭 |
| `structure` | `filter` 默认排除双端确认的提前固定序列，`audit` 只报告，`off` 关闭 |
| `r1_anchor` | R1 反向互补后紧邻 UMI1 上游的序列，至少 8 nt 大写 ACGT。默认 `GAGAATTCCA`，按实际文库调整 |
| `extended_linker` | UMI2 后的长固定序列，至少 16 nt 大写 ACGT，开头与 FB 配置的 `downstream_linker` 相同。标准模板采用 `GAAGTCACCCATATAAGAAA`，自定义 linker 时按实际设计填写 |
| `min_r1_q`、`max_r2_q` | Phred+33，阈值包含端点。要求 0 ≤ max_r2_q < min_r1_q ≤ 93 |
| `max_differences` | 允许双端 UMI 的不同碱基总数上限，默认 3 |
| `min_loss` | 相对实测 FB 末端加 UMI2 设计长度，长固定序列至少提前多少位，默认 4，最低 2 |

首次运行时建议两项都用 `audit`。两项分别控制，任一项用执行模式都可能改变最终计数。保持双审查可复现关闭时的分子表。正式启用时，将 `consensus` 改成 `correct`，将 `structure` 改成 `filter`。不需要改变 rmMP 阈值。旧的提取表缺少双端证据，首次开启请从 FASTQ 运行 `tagforge run`。提取窗口和锚点不变时，切换审查与执行模式可复用提取结果。

## 逐条判定

1. 从反向互补的 R1 找唯一的精确上游锚点。质量字符串只反转。提取两端必要的序列和质量窗口，长度覆盖最长 FB、允许的移位及固定序列。不按 read ID 拼接。双端覆盖不足、锚点多解或缺失时保留原判定。
2. **纠错**要求 R2 的 FB 零移位、全长精确且边界正常。R1 在预期坐标必须呈现相同的完整 FB 和唯一的下游 linker，UMI 只能含 ACGT。每个不同位点都要达到 R1 的质量下限和 R2 的质量上限，差异总数也须合格。整条使用反向互补的 R1 UMI。不会逐位拼接新 UMI，也不会改写 PB 或 FB。原本不合格的 UMI 不会被此功能救回。
3. **结构检查**在窗口内搜索完整长固定序列，允许起点早至 FB 内部。只有提前量达到 `min_loss`、两端完整前缀直至固定序列末端逐碱基相同且无 N、固定序列唯一、预期位置也没有正常 linker 时，才标为 `confirmed`。单端命中、矛盾、缺失或单纯的高频 UMI 不能触发排除。已有 linker 策略先行，已排除的 reads 不会重复统计。默认单碱基异常仍交给[已有 indel 审查](umi-artifacts.zh-CN.md)。
4. 结构过滤优先。排除的 reads 不进入聚类或 indel 恢复。经双端纠正的 read 可参与 directional 聚类，在 indel 证据表中标记为 `paired_corrected`，不会增加主分子的原位直接支持数。之后照常运行 rmMP。输入 UMI 和支持数改变后，即使 rmMP 阈值保持不变，最终 PB×FB 检出也可能变化。

## 结果与解释

- `02_corrected/*.correction_qc.json` 的 `paired_umi`、quick-test、单样本 HTML 和 Excel 报告包含双端摘要。`examined` 为原有检查通过的 read 对数，每对贡献一个 `consensus_*`、一个 `structure_*` 和一个 `action_*` 状态。审查模式下关注 `consensus_candidate` 和 `structure_confirmed`。实际改变看 `action_correct`、`action_filter`。
- `02_corrected/*.paired_umi.parquet` 只记录双端 UMI 差异或长固定序列提前的事件，即使关闭完整 trace 也会输出。`source_row` 为从 0 开始的分片号和从 1 开始的片内行号。`differences` 是拼接 UMI 的 0 基坐标，`mate_q` 和 `r2_q` 按同样顺序列出质量值，`early_start` 为 R2 的 0 基坐标。启用完整 trace 时，FB 行记录判定详情。
- `03_molecules/*.umi_composition.tsv` 在 rmMP 后按 FB 和 UMI 片段分别统计分子，每条分子权重为 1。各位置从 1 开始，给出 A/C/G/T 计数。半段不同序列数、最高频序列和频率在同一片段各行重复，最高频并列时展示字典序最小的序列。表中异常仅用于定位问题。
- 两端测量的是同一物理片段。双端一致不能排除测序前已存在的变异，也不能把 UMI 数解释为抗体数。判断是否改善自身聚集应同时比较相似 UMI 配对、全部同 FB 配对、按丰度校正的 O/E 和 PB×FB 二元检出。
