# ssrgt 输入与输出详解

本文档详细说明 `ssrgt` 命令行程序接受的全部输入、格式约束、输出目录结构以及每个输出文件的字段定义。算法与分型判定细节见 [analysis_logic.html](analysis_logic.html)；本文档只关注「输入什么、输出什么」。行为以当前源码（`src/cli.rs`、`src/inputs.rs`、`src/amplicut_stage.rs`、`src/primer_cluster.rs`、`src/pipeline.rs`、`src/genotype.rs`、`src/flank.rs`、`src/allele_catalog.rs`、`src/reference.rs`）为准。

## 1. 数据流总览

```
命令行参数
  ├─ 输入 FASTQ 文件/目录 ──► barcode 展开与校验
  ├─ 引物表 -p            ──► 引物名称与引物序列
  ├─ 参考 FASTA --reference-fasta ──► reference_anchored 策略专用（可选，见 2.4）
  └─ -o 输出目录           ──► 目录检查（非空需 --force）

(1) amplicut：按 barcode × primer 拆分 reads
        └─► <out_dir>/amplicut/<barcode>__<primer>.fastq + 统计报告
(2) primer-cluster 过滤（默认开启：--primer-cluster-filter true；false 关闭）
        └─► <out_dir>/primer_cluster/filtered/ 作为后续测量输入
(3) 每个 barcode × primer locus：
        template_ssr / cluster_consensus / prod_catalog_v1 / reference_anchored
        └─► 测量计数 → 分型
(4) 输出：
        ├─ <out_dir>/calls.tsv                         （始终写）
        ├─ <out_dir>/flanks.tsv                        （始终写）
        ├─ <--diagnostics path>                       （可选，直接写到指定路径）
        └─ <--catalog-diagnostics path>               （可选，仅 prod_catalog_v1，直接写到指定路径）
```

所有阶段数据保存在内存中；除上文列出的文件和 amplicut / primer-cluster 自带的报告文件外，不写中间工作文件。

## 2. 输入

### 2.1 命令行参数

基本用法：

```bash
ssrgt -p primers.csv -o out_dir [OPTIONS] INPUT...
```

#### 必需参数

| 参数 | 说明 |
|---|---|
| `-p, --primers <FILE>` | 引物表文件（规范 3 列格式，见 2.2）。 |
| `-o, --out_dir <DIR>` | 输出目录。不存在时自动创建；已存在时必须为空，除非同时指定 `--force`。若路径存在但不是目录则报错。 |
| `INPUT...` | 一个或多个 barcode FASTQ 文件或目录（见 2.3），至少一个。 |

#### 输出与输入控制

| 参数 | 默认值 | 说明 |
|---|---|---|
| `--force` | `false` | 允许写入非空输出目录。只删除/替换本流程拥有的输出：`<out_dir>/amplicut`、`<out_dir>/calls.tsv`、`<out_dir>/flanks.tsv`；目录中其他文件保留。启用 primer-cluster 时，其输出目录单独按同样语义校验/清理（只清理该阶段拥有的 3 个文件与 3 个目录）。 |
| `--diagnostics <FILE>` | 无 | 可选，写出逐 locus 测量诊断 JSON Lines（见 3.6）。 |
| `--run-id <ID>` | 由 `<out_dir>` 目录名派生：去掉开头的 `run_`，为空则用 `run` | 写入 primer-cluster 输出（`primer_clusters.tsv` 的 `run` 列、QC JSON 的 `run` 等）的运行标签。 |

#### Flank 发现策略

| 参数 | 默认值 | 说明 |
|---|---|---|
| `--flank-discovery <MODE>` | `prod_catalog_v1` | `prod_catalog_v1`（默认）：引物锚定全扩增子等位基因 catalog（PRD-03）；`template_ssr`（别名 `mode`）：单一模板 + 模板 SSR 发现；`cluster_consensus`（别名 `prod_v4t_d7`）：按长度簇共识发现 flank；`reference_anchored`：用外部参考扩增子 FASTA 引导 SSR 区域发现与 flank 提取（见 2.4）。 |
| `--reference-fasta <FILE>` | 无 | 仅 `reference_anchored` 策略使用的参考扩增子 FASTA（格式与 header 匹配规则见 2.4）。选择 `reference_anchored` 时必须提供；提供 `--reference-fasta` 但策略不是 `reference_anchored` 时报错。 |
| `--repeat-normalize <BOOL>` | `true` | 是否开启 stage-2 read 级重复区边界归一化。对所有策略生效；`false` 时复现 stage-1 锚定长度。 |
| `--modal-guard <BOOL>` | `true` | 纯合区域 modal fallback 守卫开关。 |
| `--modal-margin-per-read <F64>` | `0.05` | modal guard 的每 read 平均 log-likelihood 容差（nats/read），必须有限且 `>= 0`。 |
| `--het-refine <BOOL>` | `true` | 杂合对 modal 精修开关（默认开启）；开启后同时把 adjacent minor 阈值放宽到 `0.25`（minor 等位基因更长时）、`dlln_adj` 设为 `0.39`。 |

#### `prod_catalog_v1` 专用参数

| 参数 | 默认值 | 说明 |
|---|---|---|
| `--catalog-measure-mode <MODE>` | `tract` | `cigar`（别名 `cigar_diff`）、`cigar_norm`、`tract`、`allele_tmpl_tract`（别名 `allele_tmpl`）。 |
| `--catalog-gate <GATE>` | `hybrid` | `off`：始终使用 catalog 测量/flanks；`hybrid`（默认）：满足结构缺陷条件时用 catalog，否则回退 `cluster_consensus`；`shadow`：仅写 catalog 诊断，最终仍用 `cluster_consensus` 测量/flanks。 |
| `--catalog-branch-flanks <BOOL>` | `false` | 对 `boundary_allele_specific` 位点额外输出逐等位基因 branch flank 行（`region_id=<primer>_l<idx>_a<allele_idx>`）。 |
| `--catalog-diagnostics <FILE>` | 无 | 仅当 `--flank-discovery prod_catalog_v1` 时写出的 catalog sidecar 诊断 JSON Lines（见 3.7）；其他策略下静默忽略。 |
| `--catalog-primer-mode <MODE>` | `auto` | `auto`：自动检测并修剪引物端，若 reads 看起来已去引物则回退 `insert_only`；`insert_only`：不修剪，按已去引物 insert 处理。 |

#### Primer mismatch-cluster 过滤参数（默认开启）

| 参数 | 默认值 | 说明 |
|---|---|---|
| `--primer-cluster-filter <BOOL>` | `true` | 在 `amplicut` 与 SSR 测量之间启用引物错配簇共识识别与 paralog/off-target 分流（默认开启；`false` 关闭）。 |
| `--primer-cluster-min-reads <USIZE>` | `10` | mismatch 簇形成 consensus 的最小 reads 数，必须 `>= 1`。 |
| `--primer-cluster-consensus-frac <F64>` | `0.80` | 簇内主导 consensus 的最小 read 比例，`[0, 1]`。 |
| `--primer-cluster-signature-frac <F64>` | `0.80` | 同一 signature 在簇内的最小 read 比例，`[0, 1]`。 |
| `--primer-cluster-paralog-identity <F64>` | `0.90` | paralog/off-target 判定的非 SSR identity 阈值，`[0, 1]`。 |
| `--primer-cluster-allele-identity <F64>` | `0.95` | 候选同源等位基因判定的非 SSR identity 阈值，`[0, 1]`。 |
| `--primer-cluster-cross-sample-presence <F64>` | `0.80` | paralog/off-target 判定的跨样本 presence 阈值，`[0, 1]`。 |
| `--primer-cluster-output-dir <DIR>` | `<out_dir>/primer_cluster` | primer-cluster 阶段输出目录。 |
| `--primer-cluster-review-in-genotyping <BOOL>` | `false` | 是否把 `REVIEW` 簇保留进主 locus SSR 分型；`false` 时路由到 `review/`。 |

`--modal-margin-per-read`、`--primer-cluster-min-reads` 及五个 `[0,1]` 比例参数会在启动时校验，非法值直接报错退出。

### 2.2 引物表（`-p/--primers`）

引物表由 `amplicut::load_primers` 解析，使用规范 3 列（canonical）格式：

```
name,forward,reverse
PG01,ACGTACGTACGTACGTACGT,TTGCAAGCTTGCAAGCTTGC
```

- 三列依次为：引物名、正向引物序列、反向引物序列；也可用制表符、分号或空白分隔。
- **方向约定**：`forward` 与 `reverse` 两列的序列均按 **5' → 3'** 方向书写（即引物合成时的标准写法）。程序内部会自行取反向引物的反向互补序列用于匹配 read 右端，无需在表中预先写成 3' → 5' 或反向互补形式。
- 无表头或有表头都可；有表头且列名可映射时也接受。
- 表头别名包括：名称列 `primerid/id/name/primername/primer/引物名称/引物编号/名称`；正向列 `forward/forwardprimer/fwd/f/正向引物/正向`；反向列 `reverse/reverseprimer/rev/r/反向引物/反向`（匹配时忽略大小写和非字母数字字符，并支持前缀匹配）。

通用规则：

- 分隔符根据首条非注释行自动检测：制表符、逗号、分号或空白；支持双引号包裹字段（内部 `""` 转义）。
- 忽略空行以及 `#` 开头的注释行；UTF-8 BOM 会被去除。
- 序列去空白、去外层引号、转大写；只允许 `ACGTN`，长度必须在 8–60 bp 之间。
- 至少包含一个引物；引物名大小写不敏感地唯一；名称与序列都不能为空。
- `ssrgt` 额外要求规范 primer 名满足文件命名安全规则：非空、长度 ≤ 120 字符、只含字母数字（含 Unicode 字母数字）与 `.`、`_`、`-`，不能以 `.` 开头或结尾，不能是 Windows 保留名（`CON/PRN/AUX/NUL/COM1-9/LPT1-9`），不能（大小写不敏感地）为 `unmatched`，且大小写不敏感唯一。违反时在 `amplicut` 运行前报错。
- `prod_catalog_v1` 的 `--catalog-primer-mode auto` 也会使用同一份引物表里的 F/R 序列做引物端修剪。

### 2.3 Barcode FASTQ 输入（`INPUT...`）

#### 路径展开与 barcode 规则

- 显式给出的**文件路径**直接使用，不要求 `.fastq` 扩展名；barcode 为文件名去掉最后一个扩展名后的 stem（例如 `sample.txt` → `sample`，`barcodeA.fastq` → `barcodeA`）。
- 显式给出的**目录**只扫描顶层（不递归），只取普通文件且扩展名精确为 `.fastq`（大小写敏感）；不会读取 `.fastq.gz` 或子目录。
- 若目录中没有任何 `.fastq` 且没有其他显式文件，报错 `no .fastq inputs found`。
- barcode 必须满足：
  - 非空，长度 ≤ 120 字符；
  - 只含 ASCII 字母、数字、`.`、`_`、`-`；
  - 不能以 `.` 开头或结尾；
  - 不能是 Windows 保留设备名；
  - 不能与其他 barcode 大小写不敏感重复。
- 所有 barcode 按字典序排序后进入流程，输出行也按该顺序排列。

#### FASTQ 内容与 amplicut 预处理

- 标准 4 行 FASTQ 记录（`@name`、序列、`+`、质量）。
- 每个 barcode FASTQ 视为已按 barcode 拆分好的样本文件；程序内部按 barcode × primer 切分。
- 内部 `amplicut` 固定配置（不暴露为 CLI 参数）：
  - `split_multi=true`：一条 read 含多个扩增子时切成多条，切分后的记录名追加 `/<fragment_index>`；
  - `max_edits=2`：引物端最多容忍 2 个编辑；
  - `normalize_orientation=true`：统一为正向引物在前的方向；
  - `trim_primer=false`：输出 reads **保留引物序列**；
  - `min_read_q=20`、`min_inner_len=15`、`min_span=50`、`max_span=800`、`seed_len=12`；
  - `recursive=false`、`merge_by_primer=false`、`keep_unmatched=false`：不保留未匹配 reads 的 FASTQ；
  - `workers=8`、`batch_size=20000`、无进度输出。
- 未匹配任何引物对、质量不达标、引物编辑数 > 2、inner 长度 < 15 或 span 不在 50–800 范围的 read 被丢弃。
- 某个 barcode × primer 没有任何匹配 reads 时，其 `<barcode>__<primer>.fastq` 不会生成；下游把缺失文件当作 0 reads 处理，因此 `calls.tsv` 仍会为该组合输出一行。

### 2.4 参考扩增子 FASTA 输入（`--reference-fasta`，仅 `reference_anchored`）

`reference_anchored` 策略用外部参考扩增子序列引导 SSR 区域发现与 flank 提取，再用这些 flank 对 reads 做锚定测量。参考 FASTA 每个引物位点一条记录，标准 FASTA 格式（`>` 开头 header 行，其后为序列行，多行序列自动拼接）：

```
>PM01 chr1:100-400
ACGTCGTA...
>PM02 chr1:500-800
...
```

**Header 匹配规则**：每条记录 header 的第一个空白分隔 token 必须与内部引物名**直接相等**。内部引物名是 `amplicut::load_primers` 剥去尾部 `F`/`R` 后的名字（例如引物表中的 `PM01F`/`PM01R` 均剥为 `PM01`），因此 header 必须使用剥后的名字，而不是引物表里的原名：

- 正确：`>PM01 chr1:...`（或裸 `>PM01`）；
- 错误：`>PM01F`、`>PM01R`（带 F/R 后缀不匹配）。

匹配为区分大小写的精确匹配，无别名、无大小写归一化；header 第一个 token 之后的描述文字不影响匹配。

- 某个引物在参考 FASTA 中没有对应记录时，该 locus 直接报错，整个运行失败（硬错误，不会静默跳过）。
- 参考 FASTA 中多余的记录（无对应引物）不影响运行。
- 该 FASTA 序列即 `reference_anchored` 策略的测量模板：SSR 区域在参考序列上发现（`find_ssr_hits_v09`），reads 以该序列为模板做锚定测量；`calls.tsv` 的 `template_len` 即参考序列长度（见 3.4）。

### 2.5 运行时不需要其他外部输入

除可选的 `--reference-fasta`（仅 `reference_anchored` 策略）外，运行时不需要其他外部输入：参考面板误差模型与统计数据在编译期通过 `src/panel_data.rs` 嵌入二进制，运行时不读取外部面板表、Python 文件或模型文件。

## 3. 输出

### 3.1 输出目录布局

```
<out_dir>/
├── amplicut/
│   ├── <barcode>__<primer>.fastq              # 每个有匹配 reads 的 barcode × primer
│   ├── amplicut_summary.tsv                   # 每个输入文件一行 + TOTAL 汇总行
│   ├── amplicut_primers.tsv                   # 每个引物一行统计
│   ├── amplicut_inner_length_hist.tsv
│   ├── amplicut_inner_length_hist_by_file_primer.tsv
│   ├── amplicut_read_q_hist.tsv
│   ├── amplicut_frag_count_hist.tsv
│   ├── amplicut_report.txt
│   └── amplicut_run.json
├── calls.tsv                                  # 每个 barcode × primer 一行
├── flanks.tsv                                 # 每个被接受的 SSR flank 对一行
├── <--diagnostics 指定的路径>                 # 可选，直接写到该路径（不强制位于 out_dir 下）
├── <--catalog-diagnostics 指定的路径>         # 可选，仅 prod_catalog_v1，直接写到该路径
└── primer_cluster/                            # 默认开启（--primer-cluster-filter true；关闭时不存在；或自定义目录）
    ├── primer_clusters.tsv
    ├── primer_consensus.fasta
    ├── primer_cluster_qc.json
    ├── filtered/<barcode>__<primer>.fastq
    ├── offtarget/<barcode>__<primer>.fastq    # 仅有 off-target reads 时写出
    └── review/<barcode>__<primer>.fastq       # 仅有 review reads 时写出
```

- 所有文本文件使用 UTF-8、`\n` 换行；TSV 字段若含制表符、双引号、回车或换行，按标准 TSV 规则用双引号包裹并把内部 `"` 写成 `""`。
- `calls.tsv`、`flanks.tsv`、JSONL 诊断均按确定顺序排序写出，便于 diff。
- 诊断文件路径若已存在会被直接覆盖（不受 `--force` 管理）。
- 任一步骤出错时整个命令返回非零；可能留下部分已写出的 amplicut / primer-cluster 文件，但不保证完整输出。

### 3.2 `amplicut/`

- `<barcode>__<primer>.fastq`：匹配到该引物对的 reads，已做方向归一化、多扩增子切分；reads 中**保留引物序列**（`trim_primer=false`）。文件在首次写入匹配 read 时惰性创建。
- 其余 8 个文件是 `amplicut` 库自带的运行报告/统计（汇总 TSV、逐引物统计、长度/质量/片段数直方图、文本报告、JSON manifest），用于检查拆分质量与未匹配原因；后续 `ssrgt` 阶段不依赖它们。
- 因为 `keep_unmatched=false`，不会生成 `*__unmatched.fastq`。

### 3.3 `primer_cluster/`（默认开启：`--primer-cluster-filter true`；`false` 时跳过）

启用后，SSR 测量读取 `<primer_cluster_output_dir>/filtered/` 而不是 `<out_dir>/amplicut/`；`calls.tsv` 的 `n_reads` 因此反映过滤后进入测量的 reads 数，`calls.tsv`/`flanks.tsv` 列结构不变。

#### 3.3.1 `primer_clusters.tsv`

每个 barcode × primer × signature 簇一行，26 列：

```
run  sample  primer  cluster_id  class  n_reads  frac_of_locus  match_signature
edit_count  edit_positions  consensus_len  consensus_reads  consensus_frac
identity_to_main  non_ssr_diffs  cross_sample_presence  ratio_distribution_flag
classification  reason  signature_frac  non_ssr_identity  non_primer_non_ssr_diffs
present_cluster_loci  max_ratio  allelic_band_fraction  total_locus_reads
```

| 列 | 含义 |
|---|---|
| `run` | 运行标签（`--run-id` 或由 `<out_dir>` 派生）。 |
| `sample` | barcode。 |
| `primer` | 规范引物名。 |
| `cluster_id` | 簇编号，如 `exact`、`m1_...`。 |
| `class` | 簇的原始分类标签：`EXACT` 或 `MISMATCH`（`m1`/`m2` 等错配等级体现在 `cluster_id` 中）。 |
| `n_reads` | 该簇 reads 数。 |
| `frac_of_locus` | 该簇占该 locus 总 reads 的比例（4 位小数）。 |
| `match_signature` | 规范引物端错配 signature，例如 `F:sub@21:G>T(3p);R:exact`。 |
| `edit_count` | 两端引物编辑总数。 |
| `edit_positions` | 编辑位置/详情列表。 |
| `consensus_len` | 该簇 consensus 序列长度。 |
| `consensus_reads` | 与该 consensus 全局比对 identity ≥ 0.95 的 reads 数。 |
| `consensus_frac` | `consensus_reads / n_reads`。 |
| `identity_to_main` | consensus 与主参考的 full identity。 |
| `non_ssr_diffs` | 相对主参考、排除 SSR 区后的差异数。 |
| `cross_sample_presence` | 同一 `(primer, signature)` 在本次 run 中出现的 locus 占比。 |
| `ratio_distribution_flag` | 跨样本 ratio 分布形态标记。 |
| `classification` | 最终分类：`MAIN`、`NOISE`、`PARALOG_OFF_TARGET`、`CANDIDATE_ALLELE`、`REVIEW`。 |
| `reason` | 分类判定原因文本。 |
| `signature_frac` | 该簇内同 signature 的 read 比例。 |
| `non_ssr_identity` | 排除 SSR 区后的 identity。 |
| `non_primer_non_ssr_diffs` | 排除引物区与 SSR 区后的差异数。 |
| `present_cluster_loci` | 该 signature 在多少 locus 以达标簇出现。 |
| `max_ratio` | 该 signature 跨 locus 的最大 read 比例。 |
| `allelic_band_fraction` | ratio 落在等位分担带（0.35–0.65 或 0.75–1.0 附近）的比例。 |
| `total_locus_reads` | 该 locus 的总 reads 数。 |

#### 3.3.2 `primer_consensus.fasta`

每个非空 consensus 一条记录：

```
><barcode>__<primer>__<cluster_id> class=<class> classification=<classification> signature=<signature> consensus_len=<len>
<consensus sequence>
```

#### 3.3.3 `primer_cluster_qc.json`

单个 JSON 对象，主要结构：

- `run`、`feature`（`"primer_cluster_filter"`）、`enabled`；
- `parameters`：所有 primer-cluster CLI 阈值、`consensus_support_identity`（0.95）、`non_ssr_diff_rate_allowance`（0.01）；
- `summary`：`loci_total`、`total_reads`、`reads_by_classification`、`clusters_by_classification`、各类 reads 数与占比、受影响 locus 数；
- `per_primer`：按引物统计的 `loci_with_reads`、`total_reads` 与各类 reads 数；
- `affected_loci`：存在 `PARALOG_OFF_TARGET`/`CANDIDATE_ALLELE`/`REVIEW` 簇的 locus 及其 reads 拆分，以及非 `MAIN` 簇明细；
- `signature_stats`：每个 `(primer, signature)` 的 `cross_sample_presence`、`present_cluster_loci`、`allelic_band_fraction`、`ratio_distribution_flag`、`min_ratio`、`median_ratio`、`max_ratio`。

#### 3.3.4 分流 FASTQ

- `filtered/`：`MAIN`、`CANDIDATE_ALLELE` 始终保留；`REVIEW` 仅在 `--primer-cluster-review-in-genotyping true` 时保留。仅当该 `(barcode, primer)` 存在 `amplicut` 源 FASTQ（即有匹配 reads）时才写出文件，文件可能为空；无 reads 的位点不生成文件，下游按 0 reads 处理。
- `offtarget/`：`PARALOG_OFF_TARGET` reads；仅非空时写出。
- `review/`：`REVIEW` reads；仅非空时写出。
- `NOISE` reads 不进入任何输出 FASTQ。
- 记录保留原始 read 名与序列，并在 `@name` 后追加空格分隔的标签：
  `primer=<primer> primer_class=<classification> edit_count=<n> signature=<sig> edit_positions=<positions>`。

### 3.4 `calls.tsv`

每个 `(barcode, primer)` 一行，包括没有任何 reads 的组合；按 `(sample, primer)` 字典序排序。表头固定为 10 列：

```
sample	primer	genotype	zygosity	coordinate	n_reads	n_regions	template_len	phase_support	region_summary
```

| 列 | 类型/取值 | 含义 |
|---|---|---|
| `sample` | 字符串 | barcode（来自输入 FASTQ 文件名 stem）。 |
| `primer` | 字符串 | 引物表中的规范 primer 名。 |
| `genotype` | 字符串 | 最终基因型，长度单位为 **bp**（不是拷贝数）：纯合为单个数字（如 `90`）；杂合为升序的 `a/b`（如 `84/90`）；无判定为 `.`。 |
| `zygosity` | `hom` / `het` / `no_call` | 合子性。 |
| `coordinate` | 固定 `ssr_region` | 兼容原 Python 流程的固定坐标列。 |
| `n_reads` | 整数 | 该 locus 进入测量的 reads 数：默认（primer-cluster 过滤开启）来自 `primer_cluster/filtered/<barcode>__<primer>.fastq`；使用 `--primer-cluster-filter false` 关闭过滤时来自 `amplicut/<barcode>__<primer>.fastq`。无 reads 时为 `0`。 |
| `n_regions` | 整数 | 测量阶段得到的 SSR 区域数（`regions.len()`）；无 SSR 时为 `0`。 |
| `template_len` | 整数 | `template_ssr`：所选模板序列长度；`cluster_consensus`：原始 reads 长度的上中位数；`prod_catalog_v1`：（按 primer mode 去引物后的）insert 长度中位数；`reference_anchored`：参考 FASTA 中该引物对应参考序列的长度；无数据时为 `0`。 |
| `phase_support` | 整数 | 多区域定相最佳配置的联合 read 支持数（来自 `vec_counts`）；单区域、纯合或无定相时为 `0`。 |
| `region_summary` | 字符串 | 各区域的判读摘要；无 SSR 时为 `NO_SSR(whole):...`；有区域但全部未能判读时为空字符串。 |

`region_summary` 格式：

- 有 SSR 区域时，每个被判读的区域写成
  `R<idx>:<alleles>:<zygosity>:unit=<motif_sequences>`
  - `<idx>`：区域内序号（0 开始）；
  - `<alleles>`：该区域的等位基因长度（bp），杂合用 `/` 连接；
  - `<zygosity>`：`hom` / `het`；
  - `unit=` 后为 motif 的重复单元序列（从 motif token `MOTIFxREPS` 中取 `MOTIF`，多个不同单元按出现顺序去重后用 `,` 连接，例如 `AG` 或 `TA,TAT`）。
  - 多个区域之间用 `;` 连接。示例：`R0:84/90:het:unit=AG;R1:120:hom:unit=ATT`。
- 未找到任何 SSR 区域（`n_regions = 0`）时走 whole-read 回退：
  - 无 reads 或无法判读：`NO_SSR(whole):.`；
  - 能判读：`NO_SSR(whole):<alleles>:<zygosity>`，等位基因值为整条 read 长度（bp），例如 `NO_SSR(whole):397:hom`、`NO_SSR(whole):180/186:het`、`NO_SSR(whole):.`。
- 有区域但没有任何区域能判读时：`genotype=.`、`zygosity=no_call`、`region_summary=`（空）。
- 多区域且存在杂合区域时，`genotype` 是各区域按读段定相合并后的单倍型长度总和；`phase_support` 给出支持最佳相位的联合 reads 数。

示例（列以制表符分隔）：

```
sample	primer	genotype	zygosity	coordinate	n_reads	n_regions	template_len	phase_support	region_summary
A	P1	16	hom	ssr_region	7	1	99	0	R0:16:hom:unit=AG
A	P2	16/18	het	ssr_region	3	0	55	0	NO_SSR(whole):16/18:het
Z	P2	.	no_call	ssr_region	0	0		0	
```

### 3.5 `flanks.tsv`

所有 flank-discovery 策略都会写出该文件（无接受行时只有表头）；按 `(barcode, primer, region_id)` 排序。固定 37 列：

```
barcode  primer  region_id  left_flank  right_flank  support  support_frac  unit  motif  n_reads
anchor_support_reads  anchor_frac  repeat_support_reads  repeat_frac  max_inter_purity
cluster_support  cluster_reads  cluster_frac  n_instances  n_reliable_instances
mode_detected  ref_detected  is_hard_candidate  flank_source  flank_len_l  flank_len_r
homology_ok  homology_l  homology_r  locus_ms  locus_me  locus_lo  locus_hi
max_span  rep_span  span  motif_norms
```

#### 各策略填写情况

- **`template_ssr`**：对每个最终测量区域（含读段反馈细化后的坐标），从模板 SSR 两侧各取最多 25 bp，要求左右 flank 均 ≥ 8 bp，否则跳过。只填写：
  `barcode`、`primer`、`region_id = "<primer>_r<idx>"`、`left_flank`、`right_flank`、`span`、`unit`、`motif`、`n_reads`（该 locus 测量 reads 数）；其余列留空。
- **`cluster_consensus`**：37 列全部填写；`region_id = "<primer>_l<li>"`。
- **`reference_anchored`**：对每个最终测量区域，从参考 FASTA 序列的 SSR 区域两侧各取最多 25 bp（左右 flank 均 ≥ 8 bp，否则跳过该区域），flank 取自参考序列。只填写：
  `barcode`、`primer`、`region_id = "<primer>_l<idx>"`、`left_flank`、`right_flank`、`span`、`unit`、`motif`、`n_reads`（该 locus 测量 reads 数）以及 `flank_source = "reference"`；其余统计列留空（与 `template_ssr` 相同模式）。
- **`prod_catalog_v1`**：同样输出 37 列；`region_id = "<primer>_l<li>"`；开启 `--catalog-branch-flanks true` 时，对 `boundary_allele_specific` 位点额外输出，`region_id = "<primer>_l<li>_a<allele_idx>"`。`flank_source`：catalog 通路为 `catalog_ref` / `catalog_allele` / `catalog_branch`；`hybrid` 门控回退到 `cluster_consensus` 时为 `ref` / `allele` / `allele_weak`。其中（catalog 通路行）`support` 为最高频测量长度 reads 数、`support_frac = support / n_used_reads`；`anchor_support_reads`/`repeat_support_reads` 等于观测 reads 数 `n_obs`，`anchor_frac`/`repeat_frac = n_obs / n_raw_reads`；`cluster_support = support`、`cluster_reads = n_obs`、`cluster_frac = support / n_raw_reads`；`mode_detected = ref_detected`（0/1）；`is_hard_candidate = !ref_detected`；`max_inter_purity` 为模板区域重复纯度。注意 `--catalog-gate shadow` 下 `flanks.tsv` 实际内容来自 `cluster_consensus`（默认 `hybrid` 按门控选择 catalog 或 `cluster_consensus`，按实际选中通路填写各列）。

#### 列定义（`cluster_consensus` 为完整定义；列义以该策略为准）

| 列 | 含义 |
|---|---|
| `barcode` | barcode / sample。 |
| `primer` | 规范 primer 名。 |
| `region_id` | 区域标识：`template_ssr` 为 `<primer>_r<idx>`，`cluster_consensus`/`prod_catalog_v1`/`reference_anchored` 为 `<primer>_l<idx>`。 |
| `left_flank` | 左侧 flank 序列（通常最多 25 bp，要求 ≥ 8 bp）。 |
| `right_flank` | 右侧 flank 序列（通常最多 25 bp，要求 ≥ 8 bp）。 |
| `support` | anchor 支持 reads 数 `n_sup`（等同于 `anchor_support_reads`）。 |
| `support_frac` | `n_sup / n_reads`，4 位小数。 |
| `unit` | 重复单元长度（bp）。 |
| `motif` | motif 描述，多个时以 `;` 连接（`MOTIFxREPS` 形式）。 |
| `n_reads` | 该 locus 的 reads 总数（amplicut 或 primer-cluster filtered）。 |
| `anchor_support_reads` | 同一 read 中同时命中左右 12 bp 校验锚点的 reads 数。 |
| `anchor_frac` | `anchor_support_reads / n_reads`，4 位小数。 |
| `repeat_support_reads` | 锚点间区间经重复纯度检查（≥ 0.75）支持的 reads 数。 |
| `repeat_frac` | `repeat_support_reads / n_reads`，4 位小数。 |
| `max_inter_purity` | 锚点间区间的最佳重复纯度，3 位小数。 |
| `cluster_support` | 代表实例所在簇的 reads 数。 |
| `cluster_reads` | 该 locus 所有实例中最大簇 reads 数。 |
| `cluster_frac` | 该 locus 所有实例中最大簇 read 占比，4 位小数。 |
| `n_instances` | 合并得到的 locus 实例总数。 |
| `n_reliable_instances` | 满足可靠标准的实例数。 |
| `mode_detected` | 是否有实例来自 modal-length 簇（`1`/`0`）。 |
| `ref_detected` | 是否有实例命中参考簇（`1`/`0`）。 |
| `is_hard_candidate` | `ref_detected ? 0 : 1`。 |
| `flank_source` | flank 来源：`cluster_consensus` 为 `ref` / `allele` / `allele_weak`；`reference_anchored` 为 `reference`；catalog 见上节。 |
| `flank_len_l` | `left_flank` 长度（bp）。 |
| `flank_len_r` | `right_flank` 长度（bp）。 |
| `homology_ok` | flank 同源性检查是否通过（`1`/`0`）；参考来源默认为 `1`，等位基因来源要求两侧 15 bp 与坐标序列 identity ≥ 0.75。 |
| `homology_l` | 左侧 homology identity，2 位小数。 |
| `homology_r` | 右侧 homology identity，2 位小数。 |
| `locus_ms` | locus seed 起点（0-based coordinate；边界细化后可能更新）。 |
| `locus_me` | locus seed 终点（边界细化后可能更新）。 |
| `locus_lo` | 合并 locus 的最小起始坐标。 |
| `locus_hi` | 合并 locus 的最大结束坐标。 |
| `max_span` | 所有实例的最大 span（bp）。 |
| `rep_span` | 代表实例 span（bp）。 |
| `span` | 输出的区域 span（bp），初值同 `rep_span`，边界细化后会更新。 |
| `motif_norms` | 各实例归一化 motif 的集合，以 `;` 连接。 |

### 3.6 `--diagnostics` JSON Lines

每个 barcode × primer locus 一行 JSON，按 `(barcode, primer)` 排序；JSON 字符串按标准转义。结构：

```json
{
  "barcode": "bc1",
  "primer": "P1",
  "n_reads": 334,
  "template_len": 368,
  "raw_len_counts": {"362": 10, "368": 300},
  "regions": [
    {
      "idx": 0,
      "start": 120, "end": 150, "span": 30,
      "motifs": "AGx12", "unit": 2,
      "k_left": 6, "k_right": 6, "n_missing": 3,
      "counts_adj": {"24": 300},
      "counts_ext": {"24": 290},
      "counts_raw": {"24": 300},
      "counts": {"24": 300}
    }
  ],
  "vec_counts": {"24,52": 250}
}
```

| 字段 | 含义 |
|---|---|
| `barcode`, `primer` | locus 标识。 |
| `n_reads` | 进入测量的 reads 数（同 `calls.tsv`）。 |
| `template_len` | 同 `calls.tsv` 的 `template_len`。 |
| `raw_len_counts` | 所有原始 read 长度（bp）的直方图 `{长度: reads数}`。 |
| `regions[].idx/start/end/span/motifs/unit` | 区域的最终坐标与 motif 规格（0-based half-open 坐标）。 |
| `regions[].k_left/k_right` | 左右锚点容错参数。 |
| `regions[].n_missing` | 该区域未能测量成功的 reads 数。 |
| `regions[].counts_raw` | 原始锚定左右边界差 `d = r - l` 的直方图（可为负值）。 |
| `regions[].counts_ext` | 未归一化扩展长度直方图（`template_ssr` 为 `max(0, d + pad_l + pad_r)`；`cluster_consensus` 为 `max(0, d)`）。 |
| `regions[].counts_adj` | 分型实际使用的长度直方图：默认 `--repeat-normalize true` 且可归一时为 stage-2 规范重复 tract 长度，否则回退为 `max(0, d)`。 |
| `regions[].counts` | 当前实现与 `counts_adj` 相同。 |
| `vec_counts` | 多区域时，在所有区域都测量成功的 read 上记录各区域最终长度向量 `{ "v0,v1,...": reads数 }`；单区域时为空对象。 |

所有直方图 map 的键是字符串化的整数（长度 bp），值是 read 计数。

### 3.7 `--catalog-diagnostics` JSON Lines（仅 `prod_catalog_v1`）

每个 barcode × primer 一行 JSON，按 `(barcode, primer)` 排序。主要字段：

| 字段 | 含义 |
|---|---|
| `barcode`, `primer` | locus 标识。 |
| `gate`, `chosen`, `gate_reason` | 门控模式（`off`/`hybrid`/`shadow`）、最终采用的测量通路（`catalog`/`cluster_consensus`）与原因（如 `gate_off`、`shadow`、`boundary_allele_specific`、`n_loci_lt_3`、`catalog_empty` 等）。 |
| `n_reads_raw`, `n_reads_used`, `n_trimmed` | 原始 reads 数、参与 catalog 构建的 reads 数、自动去引物修剪的 reads 数。 |
| `primer_mode` | 实际采用的引物处理：`trimmed` 或 `insert_only`。 |
| `backbone_len`, `mode_len` | 骨干 catalog 成员长度与模态 reads 长度。 |
| `n_catalog` | catalog 成员序列数。 |
| `catalog_support_frac` | catalog 成员支持 reads 占比。 |
| `n_loci` | catalog 发现并接受的非重叠 SSR locus 数。 |
| `min_lcs_len`, `min_lcp_len` | 跨等位基因的最小公共后缀/前缀长度。 |
| `boundary_allele_specific` | 是否存在等位基因特异性边界（0/1）。 |
| `low_public_flank` | 是否存在低公共 flank 保护（0/1）。 |
| `compound_instability` | 是否存在复合不稳定区域（0/1）。 |
| `catalog_members[]` | 每个 catalog 成员：`seq_len`、`support`、`is_backbone`（0/1）、`edit_distance`。 |
| `regions[]` | 每个 locus：`idx`、`span`、`unit`、`motifs`、`template_idx`、`template_source`、`locus_lo`、`locus_hi`、`lcs_len`、`lcp_len`、`low_public_flank`、`compound_instability`、`boundary_groups`、`n_alleles_with_region`、`boundary_allele_specific`、`unique_k_left`/`unique_k_right`（无则 `-1`）、`unique_km_left`/`unique_km_right`、`left_kmer_hit_frac`、`left_kmer_unique_frac`、`right_kmer_hit_frac`、`right_kmer_unique_frac`、`n_obs`、`n_missing`、`allele_regions`。 |
| `regions[].allele_regions` | 以等位基因索引为键的对象：`{"0": {"start":..,"end":..,"span":..,"unit":..,"motifs":".."}, ...}`。 |

## 4. 策略对主输出的影响速查

| `--flank-discovery` / 门控 | `calls.tsv` 与 `flanks.tsv` 来源 | `--catalog-diagnostics` | `flanks.tsv` 行特点 |
|---|---|---|---|
| `template_ssr` | `template_ssr` | 忽略 | 仅 9 列有值，其余留空；`region_id=<primer>_r<idx>` |
| `cluster_consensus` | `cluster_consensus` | 忽略 | 37 列完整；`region_id=<primer>_l<idx>` |
| `reference_anchored` | `reference_anchored`（参考 FASTA 引导） | 忽略 | 仅 10 列有值（含 `flank_source=reference`），其余留空；`region_id=<primer>_l<idx>` |
| `prod_catalog_v1` + `--catalog-gate hybrid`（默认） | 满足条件时 catalog，否则 `cluster_consensus` | 写出 | 按实际选中的通路输出 |
| `prod_catalog_v1` + `--catalog-gate off` | catalog | 写出 | 37 列；`flank_source` 为 `catalog_ref`/`catalog_allele`（可选 branch 行） |
| `prod_catalog_v1` + `--catalog-gate shadow` | `cluster_consensus`（catalog 仅诊断） | 写出 | 同 `cluster_consensus` |

无论哪种策略，`calls.tsv` 与 `flanks.tsv` 的列结构完全一致；启用 primer-cluster 过滤也只改变进入测量的 reads 与 `calls.tsv.n_reads`，不改变 schema。
