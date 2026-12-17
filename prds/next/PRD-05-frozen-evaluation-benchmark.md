# PRD-05：冻结评测基准与统一指标框架（FrozenEvaluationBenchmark v1）

| 项 | 内容 |
|---|---|
| 状态 | 待评审（下一步第 1 项） |
| 优先级 | **P0** |
| 范围 | 离线评测工具、基准数据快照、报告/manifest 规范；不改生产算法与输出 schema |
| 依赖 | 无（后续 PRD-06~11 均在其上做选择与验收） |
| 预估工作量 | 2–3 人日 |
| 验收目标 | 同一份输出 + 同一基准能精确复现已知数字（v15 733/743、v40 714/724、v41 701/724、prod_catalog 最佳 720/743）；所有后续报告分母一致且带 manifest；支持固定 743 / all920 两套口径与 truth 指标 |

---

## 1. 背景与问题

1. **分母漂移**：同一批两 run 数据在历史 run 中出现 724、743、742、920 四种可评估位点数。
   - `runs/job08_version_flankdiscovery_prod_catalog_v1/tuning/eval_calls.py` 根据策略自身输出的 `calls.tsv` 中 `n_reads` 判断是否 `<100` 并剔除，导致不同策略的 724/743 分母不同（例如 `prod_catalog_v1` hybrid/off 组合 `removed=177, eval=743`，`h3_pc_*` `removed=196, eval=724`；PRD-01~04 均为 724）。
   - `eval_fixed.py` 用 raw baseline calls 的 read 数固定保留集（fixed_n=743），但与 `summary.json` 的口径未统一，历史结果难以直接对比。
2. **指标脚本散落**：`make_report.py`、`eval_calls.py`、`eval_fixed.py` 分别散落在 `runs/job08_*` 目录，解析 genotype/zygosity 的规则各自实现，truth 指标（`validate_flanks_prod.py`）与两 run 一致性报告不在同一流程。
3. **选择乐观**：`prod_catalog_v1` 30 组参数扫描直接在待评估集上比较，没有 dev/held-out 切分与完整运行记录（每组的 flags、二进制 hash、分母）。
4. **指标口径不完整**：
   - 只报总一致率，缺少 fail/hard/compound/single/低深度/no_call 分层；
   - 缺少 `template_len`（whole-length）一致性在报告中的固定位置；
   - 缺少 flank 专项指标：flank-pair 对称率、exact/fuzzy anchor、多位置率、边界 motif 污染、`valid_frac` 分布；
   - truth recall/hard recall/precision_core/conservative/Jaccard 未纳入同一次评估。

## 2. 目标 / 非目标

### 目标
1. 在仓库内建立版本化基准目录（建议 `eval/benchmark_v1/`），冻结：
   - 输入 run 配对关系（23 对 barcode）与每个 run 的 FASTQ manifest（路径 + sha256 + reads 数）；
   - 固定保留位点：`loci_fixed743.tsv`（两 run 对应 barcode×primer 原始 reads 均 ≥100）与 `loci_all920.tsv`（全部候选），并给出生成脚本；
   - truth 集引用与 manifest（`runs/job08_flank_methods/e2e/truth_prod_v2_inner/truth/amp_regions.tsv`、`runs/job08_flank_validation/truth/amp_regions.tsv` 的 sha256）。
2. 提供统一评测入口（建议 `eval/run_eval.py`）：
   - 输入：两个 run 的输出目录（或 calls/flanks/diagnostics 路径）+ 基准版本 + 标签；
   - 输出：`metrics.json`（机器可读、固定 schema）、`per_locus.tsv`、`report.html`（沿用现有两报告：length 一致性 & het/hom 一致性，包含图表规范）；
   - manifest：`git_sha`、`binary_sha256`、完整 flags、基准版本、输入 hash、时间戳、执行命令。
3. 指标 schema 覆盖：
   - 总体：`total_candidate / removed_low_reads / evaluated / no_call`；
   - 核心：length_consistent、het_hom_consistent、template_len_consistent（分别给出分子/分母/比例）；
   - 分层：按 v33/上一基线的不一致类别（fail/hard/compound/single/weak/low_depth）分组报告；
   - flank 专项（读取 flanks.tsv/diagnostics）：flank-pair 两 run 对称率、exact/fuzzy anchor 比例、多位置率、边界 motif 污染率、`valid_frac` 分位数；
   - truth（可选输入）：recall / hard recall / precision_core / precision_conservative / 跨 run flank Jaccard；
   - 变化明细：相对指定 baseline 的修好/弄坏位点列表（delta）。
4. 评测协议：在基准里固定 dev/held-out 切分（可复用历史开发集 742 / 评估集 920 思路，或按位点稳定 hash 50/50，需评审确认），规定参数扫描只在 dev 上选择、在 held-out 上只报告一次；所有 sweep 结果写入 `runs/.../sweep_manifest.jsonl`。

### 非目标
- 不改任何生产代码路径与默认输出；
- 不引入跨 run 运行时逻辑（评测脚本只离线读取两 run 输出）；
- 不重做图表设计（沿用现有 HTML 规范：比例 y 轴、15% 与 60% 线、两报告）。

## 3. 方案设计

### 3.1 目录与产物

```
eval/
  benchmark_v1/
    README.md
    pairs.tsv                 # idx, run1_barcode, run2_barcode
    manifest.json             # 输入文件 sha256/read 数、truth sha256、生成时间
    loci_fixed743.tsv         # run1_reads>=100 && run2_reads>=100（原始 FASTQ 计数）
    loci_all920.tsv           # 全部 barcode×primer 位点
    classify_v33.tsv          # 离线归因标签（fail/hard/compound/single/weak）
  run_eval.py                 # 统一入口（metrics.json + per_locus.tsv + HTML）
  lib/
    parse.py                  # calls/flanks/diagnostics/truth 解析
    metrics.py                # 指标计算（纯函数，可单测）
    report.py                 # HTML 渲染
  tests/
    test_metrics.py           # 用小型 fixture 锁定口径
```

### 3.2 固定口径细节

- **read 计数来源**：low-read 剔除必须使用原始 FASTQ 中该 barcode×primer 的配对 reads 数（或冻结的 `loci_fixed743.tsv`），不再依赖任何策略输出的 `n_reads`。
- **genotype 解析**：沿用 `eval_calls.py` 的规则（`,`/`/` 分隔、`round(float)`、排序成 tuple；空/./NA/NaN 视为缺失），集中到 `lib/parse.py` 并加单测。
- **het/hom 一致性**：仅比较 `hom`/`het`，`no_call` 单列统计，不计入一致也不静默当不一致。
- **template_len 一致性**：两 run `template_len > 0` 且相等；同时报告差值分布（如 v15 的 +2×9、+1×5、-2×3 及少数大差）。
- **一致性 vs 变化**：报告必须区分 `net` 与 `fixed/broke` 列表，防止只看总数掩盖回归。

### 3.3 评测入口 CLI 示例

```bash
python3 eval/run_eval.py \
  --benchmark eval/benchmark_v1 \
  --label v15_template_ssr_het \
  --run1-dir runs/.../run_20261208_Run0001 \
  --run2-dir runs/.../run_20261213_Run0001 \
  --flags-file runs/.../flags.json \
  --truth-runs runs/job08_flank_methods/e2e/truth_prod_v2_inner/truth/amp_regions.tsv \
  --out runs/job08_eval_v1/v15_template_ssr_het
```

输出目录必须遵守不覆盖语义（存在则报错，或要求显式 `--force` 仅覆盖本工具拥有的四个文件）。

## 4. 参数默认值

| 参数 | 默认 | 说明 |
|---|---|---|
| `min_reads` | 100 | 冻结保留门槛（与任务描述一致） |
| `genotype_round` | nearest-int | 沿用现行解析 |
| `dev_split` | 待评审（建议按 stable hash） | 参数搜索用；held-out 只报一次 |
| `report_dual` | true | 同时输出 length 与 het/hom 两个报告 |

## 5. 纯 Rust 实现设计

本 PRD 为**离线评测工具**，可用 Python（与现有 `runs/*/make_report.py`、`eval_common.py` 一致），不进入生产二进制。需满足：
- 不依赖网络；只读输入输出目录；
- 确定性（排序稳定、浮点格式固定），同一输入两次运行 `metrics.json` 字节一致；
- 脚本、基准小表与单测入库 git；大输入（FASTQ）只存路径+sha256，不复制。

## 6. 验证与验收计划

### 6.1 回归复现（强制）
在既有 run 输出上运行 `run_eval.py`，必须复现：

| run | 期望（length / het-hom / template_len） |
|---|---|
| `runs/job08_corn_genotyping_v15_flankdiscovery_mode` | 733/743、739/743、720/743 |
| `runs/job08_corn_genotyping_v40_mode_flank_refine_shared` | 714/724、721/724、704/724 |
| `runs/job08_corn_genotyping_v41_cluster_consensus_het_refine_primer_cluster` | 701/724、722/724、637/724 |
| `runs/job08_prd01_flank_reliability_eval` | 703/724、720/724、637/724 |
| `runs/job08_prd03_allele_catalog_eval` | 702/724、719/724、637/724 |
| `runs/job08_version_flankdiscovery_prod_catalog_v1/tuning/baseline`（或其对应 combo） | 与 `metrics.txt` 一致 |

差异必须为 0 或给出书面解释并修订期望值。

### 6.2 协议与审计
- 单测覆盖 genotype 解析、缺失处理、分层计数、fixed/broke delta；
- 每次 sweep 生成 `sweep_manifest.jsonl`（每行：combo 名、flags、分母、指标）；
- held-out 访问记录：显示 held-out 被用于选择时给出警告；
- 文档说明 743 vs 724 vs 920 三个口径的用途。

### 6.3 验收门槛
- 上述回归全部精确复现；
- 任一策略输出均可在同一命令下产出 `metrics.json + per_locus.tsv + HTML + manifest`；
- 后续 PRD 的验收报告均引用此工具，不再新增散落脚本。

## 7. 风险与失败场景

1. **历史 baseline 输出缺少某些 sidecar**：评估工具需对缺失 diagnostics/flanks 优雅降级（指标标 `null` + 原因），不崩溃。
2. **dev/held-out 切分引入新的噪声**：743 位点样本量小，50/50 切分方差大；备选方案为沿用历史 dev/eval 集合划分，评审时确定并冻结在 `manifest.json`。
3. **原始 reads 计数与管线 `n_reads` 差异**：`loci_fixed743.tsv` 需一次生成并人工抽查 10 个位点（含 v15 与 prod_catalog_v1 分母差 19 个位点），确认与任务口径一致。
4. **误把评测脚本依赖带入生产**：评测目录与 `ssrgt` crate 分离，CI 不允许生产代码引用 `eval/`。

## 8. 工作量与实施阶段

| 阶段 | 内容 | 人日 |
|---|---|---:|
| S1 | 冻结基准（pairs/manifest/loci_fixed743/loci_all920/truth hash） | 0.5 |
| S2 | `lib/parse.py` + `lib/metrics.py` + 单测（覆盖 5 个历史输出复现） | 1 |
| S3 | `report.py`（双报告 HTML + delta 明细） | 0.5–1 |
| S4 | sweep manifest/held-out 协议、README、抽查 | 0.5 |
| 合计 | | **2–3** |

## 9. 参考与证据路径

- 现有口径脚本：`runs/job08_version_flankdiscovery_prod_catalog_v1/tuning/eval_calls.py`、`eval_fixed.py`、`run_combo.sh`
- 报告脚本：`runs/job08_corn_genotyping_v15_flankdiscovery_mode/make_report.py`、`runs/job08_corn_genotyping_v15_flankdiscovery_mode/consistency_all_loci.tsv`
- 各策略结果：`runs/job08_corn_genotyping_v15_flankdiscovery_mode/summary.json`、`runs/job08_corn_genotyping_v40_mode_flank_refine_shared/summary.json`、`runs/job08_prd0*_eval/summary.json`
- failure 归因：`runs/job08_flank_research/failure_analysis/REPORT.md`
- truth 集：`runs/job08_flank_methods/e2e/truth_prod_v2_inner/truth/amp_regions.tsv`、`runs/job08_flank_validation/truth/amp_regions.tsv`
