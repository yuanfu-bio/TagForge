# PI-seq 用一张表描述文库

每行写一段，按各自 read 的测序顺序排列。修改 PB 长度或插入固定序列后，程序重新计算后续坐标。FB 只需要全长白名单，同一张表可以混用 10 nt 和 12 nt。

## 已有 00_config 和 01_raw 的项目

在项目根目录运行以下命令。第一条生成模板，按文库修改后再运行后面三条。CSV 和 TSV 的内容相同，把文件扩展名换成 `.csv` 就能生成 CSV。

```bash
tagforge init-config --out 00_config/library.tsv
tagforge show-layout --config 00_config/library.tsv
tagforge validate-config --config 00_config/library.tsv
tagforge run --config 00_config/library.tsv --threads 4
```

`show-layout` 不需要 FASTQ 或白名单，先看 PB 起点和 UMI 长度。`validate-config` 读取实际白名单和面板，按每种 FB 长度显示 UMI 坐标，并显示实际启用的算法。坐标从 0 开始，右端不包含在区间内。

```text
project/
├── 00_config/
│   ├── library.tsv
│   ├── FB_info.tsv
│   └── whitelists/
│       ├── PI_1.txt … PI_5.txt
│       └── FB_full.tsv
├── 01_raw/
│   └── sample-A/
│       ├── sample-A_raw_1.fq.gz
│       └── sample-A_raw_2.fq.gz
└── 02_output/
```

直接传表时，表文件所在目录名为 `00_config` 就用它的上一级作为项目目录。表也能直接放在项目根目录。两种放法都从表所在目录读取 `FB_info.tsv`，从项目目录读取 `01_raw/` 并写入 `02_output/`。白名单可填绝对路径或相对于表所在目录的路径。

## 填写结构表

可直接复制[完整 CSV 模板](../configs/PI-seq.csv)。表为 UTF-8 文本，支持 Excel 导出的 UTF-8 BOM、空行和以 `#` 开头的注释行。列名为 `read,segment,length,sequence,whitelist`。同一 read 的行顺序决定提取顺序，请勿按列排序。

| read | segment | length | sequence | whitelist |
|---|---|---:|---|---|
| R1 | linker | | GTCA | |
| R1 | PB1 | 8 | | whitelists/PI_1.txt |
| R1 | linker | | AACC | |
| R1 | PB2 | 8 | | whitelists/PI_2.txt |
| R1 | linker | | ACAG | |
| R1 | PB3 | 8 | | whitelists/PI_3.txt |
| R1 | linker | | CCTA | |
| R1 | PB4 | 8 | | whitelists/PI_4.txt |
| R1 | linker | | GGAA | |
| R1 | PB5 | 8 | | whitelists/PI_5.txt |
| R1 | linker | | TTTCTTAT | |
| R1_RC | anchor | | GAGAATTCCA | |
| R2 | UMI1 | 8 | | |
| R2 | FB | auto | | whitelists/FB_full.tsv |
| R2 | UMI2 | 8 | | |
| R2 | linker | | GAAGTCACCC | |
| R2 | extension | | ATATAAGAAA | |

- **R1** 的 `PB1` 起按顺序编号，填写长度和各自的白名单。每个固定序列写一次，自动供相邻 PB 共用。`skip` 只填长度，跳过相应的碱基。表中示例的开头为 `GTCA`，PB1 从 4 开始。若读段含有 22 nt 前缀，先写 `R1,skip,22,,`，首个 linker 改成 `TTCAGTCA`，PB1 就从 30 开始。
- R1 有重复 linker 时，可在表尾加可选列 `linker_strategy`。在需要的 PB 行填 `length_position`，先按 PB 长度、再按与预期位置的距离选取候选。其他行留空。若五个 PB 都需要此策略，在五个 PB 行分别填写。未指定的 PB 沿用 YAML 的 `linker.strategy`，没有覆盖时为 `legacy_shortest`。
- **R1_RC** 的 `anchor` 按 R1 反向互补后的方向填写，不占 R1 正向坐标。它用于双端核对，模板默认 `GAGAATTCCA`。
- **R2** 从 UMI1 开始。依次填写 UMI1 长度、FB 全长白名单、UMI2 长度。FB 长度填 `auto` 或留空。两段 UMI 的提取坐标分别相对 FB 起点和终点计算。无需手填 `start`、`anchor` 偏移量或搜索半径。
- **R2 固定序列** 由 `linker` 和其后紧邻的 `extension` 组成。短 linker 用于定位，拼接后的全长用于结构检查。若与模板相同，可省略最后两行。自定义时两行一起填写，短序列至少 8 nt，拼接后至少 16 nt。请确认真实设计与模板一致。
- **FB 注释** 保留在独立的 `FB_info.tsv` 中。可用 `FB_ID`、`sequence`、`antibody_name` 三列全长面板，此时允许省略 FB 行的白名单路径。也可用带 ID 的全长白名单搭配 `FB_ID`、`antibody_name` 两列面板。旧的截短序列需要换成全长或按 ID 对应，详见[混合长度 FB](mixed-fb.zh-CN.md)。

## 多个项目复用同一张表

FASTQ 路径或样本名不符合上面的目录约定时，用 `tagforge init-config --library PI-seq --out 00_config/run.yaml` 生成短 YAML 和同名 TSV。已有结构表时，可直接创建一个短 YAML 引用它。下例按 `00_config/run.yaml` 的位置编写。

```yaml
library:
  type: PI-seq
  layout: library.tsv
project:
  workdir: ..
  output_dir: 02_output
barcode2_annotation:
  fb_info: 00_config/FB_info.tsv
samples:
  - sample: sample-A
    r1: 01_raw_1M/sample-A_raw_1.fq.gz
    r2: 01_raw_1M/sample-A_raw_2.fq.gz
```

运行 `tagforge run --config 00_config/run.yaml`。`library.layout` 相对 YAML 文件解析，白名单相对结构表解析。样本、注释和输出相对 `project.workdir` 解析。请用结构表替代原 `barcode1`、`barcode2`、`umi.segments` 等结构定义。原 YAML 的算法、性能和报告选项仍可使用。

## PI-seq 的默认值和兼容性

| 设置 | 默认行为 |
|---|---|
| `paired_umi.consensus` 与 `structure` | `correct` 和 `filter`，按[双端证据](paired-umi.zh-CN.md)纠错和检查提前出现的固定序列 |
| UMI 去重 | directional，Hamming 距离 1 |
| `confidence.mode` | `apply`，在并列时选择代表并记录[可信度](umi-confidence.zh-CN.md)，保留 A 到 D 全部等级 |
| `artifact_merge` | `conservative`，允许双端证据支持的 1∶1 [四类 1 bp indel](umi-artifacts.zh-CN.md) 归并。UMI1 缺失仅找回已有分子的支持 |
| `pi_seq.dominance_threshold` | 0.8，跨 PB 时要求优势 PB 的占比严格大于 80% |

直接传 CSV 或 TSV 就选择 PI-seq。原 YAML 指定 `library.type: PI-seq` 且符合相邻的相对 UMI、可变 FB 和 directional 距离 1 时，也采用上述默认值。未写锚点时使用模板序列。原 YAML 指定自定义短 linker 且没有长序列时，不推断结构过滤所需的长序列。标准文库与 PB-CB 流程不变。

显式设置优先。旧配置写了 `min_parent_reads: 3` 仍按 3 执行，删掉该项或改为 1 才允许 1∶1。`audit` 只审查指定模块，其余模块仍按各自设置运行。需要恢复旧版显式启用方式时，在 YAML 中添加以下设置。

```yaml
pi_seq:
  optimized: false
```

原固定坐标、单段 UMI 或非 directional 距离 1 的布局会提示并沿用原有显式选项。旧版 8+6 缩短窗口无法可靠推断完整结构，建议直接换成上面的表。若希望布局不兼容时停止，设置 `pi_seq.optimized: true`。更换结构或算法会使相应步骤的旧检查点失效。首次比较两个版本时可以另设输出目录。
