# 混合长度 FB 和相对 UMI

同一批 R2 可以同时含有 8+10+8 和 8+12+8 两种结构。白名单保留测序方向的**完整 FB 序列**。TagForge 从序列读取候选长度，每条 read 只接受一个 FB 和一条拼接 UMI。已有固定长度项目继续使用原配置。

## 准备输入表

建议使用含 ID 的全长白名单。下例是一个没有表头的 TSV 文件，第一列为 FB_ID，第二列为全长 sequence。

```tsv
FB0111-V01	AGCTCGGTTC
FB0416-V02	CAGTAACCGTAA
```

面板 `FB_info.tsv` 可用以下两种格式。使用两列时须带表头，程序会按 ID 查找全长序列。

```tsv
FB_ID	antibody_name
FB0111-V01	HER2-Tra
FB0416-V02	SA-Mono-1
```

三列面板可带表头，也可按下列顺序省略表头。若同时提供带 ID 的白名单，程序会核对 ID 和完整序列。

```tsv
FB_ID	sequence	antibody_name
FB0111-V01	AGCTCGGTTC	HER2-Tra
FB0416-V02	CAGTAACCGTAA	SA-Mono-1
```

- 每个物理标签使用独立的 ID、序列和名称。相同抗体的不同标签可使用不同后缀，避免在 UMI 去重时混在一起。
- 旧三列表中被截短的序列会触发校验错误。确认历史 ID 后，可另存为上述两列格式。保留旧面板供复查。
- 只提供单列全长白名单时，面板须包含全长序列。只提供三列全长面板时，可省略 `whitelist`，候选仅限面板内的序列，无法评估白名单内的面板外 FB。

## 配置 R2

下面的片段适用于 R2 从 UMI1 开始、UMI2 后紧接 `GAAGTCACCC` 的文库。保留现有项目的样本、R1 和纠错设置，使用新的输出目录。

```yaml
barcode2_annotation:
  fb_info: 00_config/FB_info.tsv
barcode2:
  name: FB
  segments:
    - segment: FB
      read: R2
      method: variable
      start: 8
      length: auto
      whitelist: 00_config/FB12nt10nt_full.tsv
      downstream_linker: GAAGTCACCC
      downstream_linker_offset: 8
      linker_search_radius: 3
      linker_policy: report
umi:
  name: UMI
  segments:
    - segment: UMI1
      read: R2
      method: relative
      anchor: FB.start
      offset: -8
      length: 8
    - segment: UMI2
      read: R2
      method: relative
      anchor: FB.end
      offset: 0
      length: 8
```

`start` 和 `offset` 的单位是碱基。坐标从 0 开始，右端点不含在区间内。下表给出无移位时的切片。

| FB 长度 | UMI1 | FB | UMI2 | 下游 linker 起点 |
|---|---|---|---|---|
| 10 nt | [0, 8) | [8, 18) | [18, 26) | 26 |
| 12 nt | [0, 8) | [8, 20) | [20, 28) | 28 |

`anchor` 引用同一条 read 上的片段名，支持 `fixed` 和 `variable` 条码。设校正后的起点为 s，匹配的全长为 L，`FB.start` 为 s，`FB.end` 为 s + L。两段 UMI 按配置顺序拼接。若 FB 从 8 左移至 7，UMI1 需要从 −1 开始，该 read 无法提供完整 UMI1。若右移至 9，则从 1 开始取 UMI1。相对定位无法恢复读段中缺失的碱基。

只改变 FB 长度时可以复用配置。FB 起点、上下游间隔、UMI 长度或 linker 发生变化时，应更新对应参数。`downstream_linker_offset` 是从 FB 末端到 linker 起点的距离。省略时从锚定到 `FB.end` 的 UMI 最远终点计算。没有下游 linker 时可同时省略这两个参数。

## 匹配和检查

- `variable` 用于单个 barcode2 片段。程序对每个长度使用独立的全长白名单索引，按条码纠错设置搜索移位和错配。关闭条码纠错时仍需精确命中全长候选才能确定边界。
- 下游 linker 使用 A/C/G/T 精确匹配。当短 FB 是长 FB 的前缀时，程序检查各自边界对应的 linker。若同一起点有 linker 支持另一种长度，则排除与之冲突的候选。缺少 linker 证据时仍可保留唯一最优候选，并记为 `linker_unconfirmed`。同分且无法区分的候选记为歧义。面板外的已知 FB 单独计数。
- `01_extracted` 保存待判定的局部序列窗口。`02_corrected` 的有效 reads 表保存全长 `FB_sequence` 和实际提取的 `UMI`。新旧结构请分别输出。
- `*.quick_test.tsv` 和 `*.correction_qc.json` 的 `layout` 项给出各长度的命中数、linker 支持数、歧义和相对片段越界数。长度命中数在面板和 UMI 过滤前统计。越界与其他诊断可能重叠，最终有效率看 `combined`，互斥拒绝原因看 `rejection` 或 `failure:*`。

## FB 与下游 linker 的双锚点检查

要在 directional 去重后审查单 read 假分子，参见[PI-seq UMI 假分子合并](umi-artifacts.zh-CN.md)。符合[PI-seq 默认布局](piseq-layout.zh-CN.md)的文库会自动启用。

先确定 FB，再检查 FB 末端与下游 linker 之间的间距。上例以 8 nt 为预期间距，在前后各 3 nt 内寻找完整的精确匹配，因此覆盖 5–11 nt。`linker_search_radius` 控制这段搜索范围，独立于 FB 纠错的 `max_shift`。没有设置 `downstream_linker` 时，请同时省略搜索半径和过滤策略。

若 FB 和 linker 同时右移一位，间距保持 8 nt，程序记录 `shifted`。若 FB 起点正常，linker 提前一位，间距只有 7 nt，直接取满 8 位会包含 linker 的第一个碱基。程序记录 `gap_short`。两种情况都不会触发补碱基、重新指定 FB 或跨 UMI 合并。FB 选择时已判为歧义、未通过面板或 UMI 检查的 reads 保留原拒绝原因。

| `linker_policy` | 进入分子计数的条件 |
|---|---|
| `report`（默认） | 仅记录双锚点检查结果，保留原有效 reads |
| `reject_conflicts` | 去掉已检测到的间距偏短、偏长或窗口内多处匹配。保留没有完整匹配和读长不足以核实 linker 的记录 |
| `require_match` | 只接受窗口内唯一的完整匹配，且间距与设计一致。FB 与 linker 同步移位且 UMI 完整时也能通过 |

固定序列的错配、截断和超出搜索范围都可能导致无法确认 linker。间距偏差本身不能确定插入或缺失发生在哪个碱基，也不能直接推算假分子数。若文库允许多种真实间距，请先使用 `report` 复核。

**读取 QC。** 预检 TSV 和正式纠错 JSON 的 `boundary` 项以通过常规检查、尚未按 linker 策略过滤的 reads 为分母。各状态互斥。

| 状态 | 含义 |
|---|---|
| `normal`、`shifted` | 间距正确，分别为无移位与同步移位 |
| `gap_short`、`gap_long` | 只有一个 linker 匹配，实测间距短于或长于设计 |
| `linker_missing`、`linker_truncated` | 搜索窗口内无匹配，后者的 read 未覆盖预期 linker 末端 |
| `linker_ambiguous` | 窗口内有多处完整匹配，包括相互重叠的匹配 |

`examined - filtered` 等于最终有效 reads 数。`filtered` 与拒绝原因 `boundary_invalid` 统计同一批记录。可用 `gap_7nt` 等字段查看实测间距分布，用 `fb_10nt:gap_short` 等字段按 FB 长度检查偏差。没有出现的细分类计数按零处理。预检及单样本 HTML 也展示汇总，正式单样本 Excel 中对应 `FB and linker` 工作表。

设置 `output.quick_test_read_details: true` 后，`*.quick_test.read_qc.tsv` 记录从 1 开始的输入序号、FB 序列、起点、长度、两端位移、linker 起点、实测间距和判定。显式启用 `output.correction_trace` 时，正式纠错轨迹的 FB 行也包含边界信息。坐标从 0 开始，未确认的 linker 位置留空。单条记录的最终去留以 `eligible` 和 `rejection_reason` 为准。

修改搜索范围会改变提取窗口，需要从原始 FASTQ 重新提取。仅修改策略时可复用相同的提取结果，重新执行纠错及其下游步骤。对照不同策略时请分别指定输出目录。

在新文库上先运行配置校验和抽样检查。

```bash
tagforge validate-config --config 00_config/config.yaml
tagforge quick-test --config 00_config/config.yaml --reads 10000
```
