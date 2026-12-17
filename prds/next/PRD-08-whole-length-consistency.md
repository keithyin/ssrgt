# PRD-08：全扩增子长度（template_len）一致性拆解与修复（WholeLengthConsistency v1）

| 项 | 内容 |
|---|---|
| 状态 | 待评审（P1，与 PRD-06 并行） |
| 优先级 | P1 |
| 范围 | `template_ssr` / `cluster_consensus` 的模板长度选取与 `template_len` 输出、相关诊断；`template.rs`、`flank.rs`/`measure.rs` 中模板长度计算 |
| 依赖 | PRD-05（固定基准与统计）；PRD-06（默认 profile） |
| 预估工作量 | 4–6 人日 |
| 验收目标 | 在固定基准上 `template_len` 一致率不低于当前最佳（v15: 720/743=96.9%），修复 `cluster_consensus` 路线 88%（637/724）的系统性差异；残余差异全部可分类（引物修剪/模板选取/真实结构）；length 与 het/hom 一致性不回归 |

---

## 1. 背景与问题

- 两 run 一致性报告除 SSR 长度（`genotype`）外还统计 `template_len`（扩增子模板总长）一致性。历史数据显示它**几乎不受 flank 算法改进影响**，但在不同 flank 策略之间差异巨大：
  - `template_ssr` + het-refine（v15）：**720/743（96.9%）** 一致；差值分布集中在 ±1~2bp（+2×9、+1×5、-2×3），另有少数大差（+6、-6、-4、-22、+45、+53）；
  - `cluster_consensus` + het-refine + primer-cluster（v41）及 PRD-01~04 评测：**637/724（88.0%）** 一致（87/724 不一致）；
  - v40（template_ssr + het-refine + primer-cluster）：704/724（97.2%）一致。
- 现有实现：
  - `src/template.rs::pick_template` 使用 `TemplateParams { frac: 0.15, min_count: 5 }`：在 `count >= max(min_count, frac * max_count)` 的序列候选中选**最长**，同长按字典序。即一个 15% 支持的更长次等位可能压过 70% 主等位成为模板——模板选取可能随文库/run 的等位比例细微变化而翻转。
  - `src/flank.rs::pick_v4_template_len` 与 `measure.rs` 的 `template_len` 计算、`allele_catalog.rs` 中 catalog 的 `template_len` 计算可能各有路径。
- 目前没有对这 87 个（cluster 路线）或 23 个（template_ssr）`template_len` 不一致位点的根因拆解，也不确定大差（+45/+53/-22）是真实的扩增子结构差异、引物修剪差异还是 off-target/多扩增子混入。

## 2. 目标 / 非目标

### 目标
1. 对固定基准上的 `template_len` 不一致位点做逐条根因分类，至少区分：
   - **T1 模板选取翻转**：两 run 选中的模板序列对应不同长度等位/同一等位的不同 consensus（可由 `pick_template` 候选规则解释）；
   - **T2 引物/修剪边界差异**：amplicut/primer trimming 后插入片段端点不同（含未修剪引物/引物错配）；
   - **T3 策略/实现差异**：`cluster_consensus` 路线与 `template_ssr` 在模板构造（cluster consensus vs pick_template）上的系统差异；
   - **T4 真实结构差异或异常 reads**：大差（如 >10bp）中真实等位差异、off-target、嵌合等。
2. 评估并改进模板选取的稳定性：
   - 测试更稳健的模板选择（如以最高支持长度/序列为主，支持度加权的 tie-break；或要求候选序列在读数中比例显著高于其他长候选）；
   - 要求任何修改在固定基准上 `template_len` 一致率提升且 **SSR length / het/hom / truth 零回归**；对 `cluster_consensus` 路线明确是否对齐到 `template_ssr` 的模板规则或标记为已弃用。
3. 输出诊断字段：每 locus 的 `template_source`（mode/longest/highest支持）、`template_support_frac`、候选长度分布摘要（top2 长度及占比）、`template_selection_flip` 标记（run-local 仅基于本扩增子，不做跨 run）。
4. 给出 T4 大差的逐条案例表，供 PRD-07/11 与 QC 报告引用。

### 非目标
- 不修改 SSR region 发现/边界算法（PRD-06）；
- 不修改分型阈值（PRD-07）；
- 不用跨 run 信息做运行时选择；
- 不承诺消灭真实结构变异导致的 template_len 差异（那是生物学/样本差异，不是 bug）。

## 3. 方案设计

### 3.1 根因拆解流程（离线脚本 + 新诊断）

1. 用 PRD-05 固定基准读取两 run 的 calls/diagnostics/flanks/amplicut 输出；
2. 对每个 `template_len` 不一致位点，从 diagnostics JSONL 取 `raw_len_counts`/候选长度分布，从 `calls.tsv` 取 `n_reads`/`n_regions`，从 flanks.tsv 取 region 坐标；
3. 标注 T1–T4，交叉验证：若将 `template_ssr` 模板选择规则替换后模拟，检验 T1 位点是否消失；
4. 产出 `runs/<eval>/template_len_analysis.tsv` 与统计摘要（按 T1–T4、按差值大小、按策略）。

### 3.2 模板选取稳定性改进（候选方案，需 dev/held-out 验证）

- 现状：`pick_template` 在 ≥15% 支持候选中取最长；
- 改进候选：
  - **方案 A（最高支持优先）**：先按支持读数为主排序（或支持率差距 ≥ 阈值如 0.2 时取最高支持长度），同支持再按长度/字典序；
  - **方案 B（长度稳定区间）**：在最长候选与最高支持候选之间，若两者支持比差距不显著（例如 max/min < 1.5），取较长者（保持旧行为）；否则取最高支持者；
  - **方案 C（显式模板来源配置）**：`--template-select {legacy, support}`，默认 legacy 兼容，profile 中切换。
- 目标优先解决 T1（小差值 ±1~2bp）与 T3（cluster 路线 87 个不一致），T4 大差单列案例。

### 3.3 诊断

- 在 `--diagnostics` JSONL per-locus 记录：
  - `template_len`、`template_count`、`template_frac`；
  - `template_top_lengths`: [[len, count_frac], ...]（前 3）；
  - `template_reason`: `longest_candidate` / `most_supported` / `fallback_mode`。
- 不改变 `calls.tsv` 列；`template_len` 在 calls 中语义不变。

## 4. 参数默认值

| 参数 | 默认 | 说明 |
|---|---|---|
| `TemplateParams.frac` | 0.15 | 保持兼容 |
| `TemplateParams.min_count` | 5 | |
| `--template-select` | `legacy`（新方案验证后经 profile 切换） | 仅 `template_ssr`/`cluster_consensus` 适用 |
| 候选支持差阈值 | 待 dev 集确定（如 1.5×） | 方案 B 用 |

## 5. 纯 Rust 实现设计

- 修改 `src/template.rs`（新增选择策略枚举与诊断统计）、`src/flank.rs`（`pick_v4_template_len` 与模板一致性检查）、`src/measure.rs`（`template_len` 来源统一）；
- `cluster_consensus` 若保留：明确其模板长度计算路径与 `template_ssr` 的关系；
- 保持 per-amplicon 独立、确定性（排序/ tie-break 明确）；
- 新选项默认关闭时输出与当前完全一致。

## 6. 验证与验收计划

### 6.1 诊断分析验收
- 固定基准 `template_len` 不一致位点 100% 归入 T1–T4；
- 给出 T1–T4 计数与案例（含 23 个 template_ssr 差值位点与 cluster 路线 87 个位点的对比）；
- 大差（|Δ|>10）逐条序列证据。

### 6.2 改进验收（如实施选择策略修改）
- 固定基准 eval743：`template_len` 一致率 ≥ 720/743 且无下降（若方案能修复 T1 则检查提升幅度）；
- SSR length 一致性 ≥ 733/743（不回归，允许持平）；het/hom ≥ 739/743；
- truth recall / hard recall / precision_core 不下降；
- fixed/broke 明细：正常位点零回归；
- all920 口径同步报告不退化。

### 6.3 兼容/隔离/性能
- `--template-select legacy` 时输出字节一致；
- 单扩增子沙箱一致、线程数无关；性能 <1.1×。

## 7. 风险与失败场景

1. **模板选取改变连带影响 flank 坐标与下游分型**：`template_len` 变化可能改变 `region_summary`/flanks 的坐标参考，需以全量指标验证；如风险高则只做诊断与文档化，不默认启用改进。
2. **T1 可能不是选择规则而是真实等位比例变化**：需用 per-read 长度直方图确认模板候选对应真实等位（而非嵌合/测序错误）；不要为追求一致性而强行让模板忽略真实次要等位。
3. **cluster 路线模板构造本质不同**：`cluster_consensus` 使用 allele cluster consensus，可能无法与 `template_ssr` 对齐；若结论是“路线固有差异”，则应作为弃用该路线的证据（PRD-06），而非修模板。
4. **小样本过拟合**：选择阈值需在 dev/held-out 验证并按 PRD-05 记录。

## 8. 工作量与实施阶段

| 阶段 | 内容 | 人日 |
|---|---|---:|
| S1 | template_len 诊断输出 + 两路线根因拆解（T1–T4）+ 案例表 | 1.5–2 |
| S2 | 模板选择候选策略实现（opt-in）+ 单测/黄金 | 1–1.5 |
| S3 | 固定基准/truth/回归/性能评估；决定是否进入默认 profile | 1–1.5 |
| S4 | 文档（含 `template_len` 定义与已知差异）+ 评审 | 0.5–1 |
| 合计 | | **4–6** |

## 9. 参考与证据路径

- 模板实现：`ssrgt/src/template.rs`（`pick_template`、`TemplateParams`）、`src/flank.rs::pick_v4_template_len`、`src/measure.rs`、`src/allele_catalog.rs`（catalog template_len）
- 一致性数据：`runs/job08_corn_genotyping_v15_flankdiscovery_mode/consistency_all_loci.tsv`（template_len 列与差值分布）、`runs/job08_corn_genotyping_v40_mode_flank_refine_shared/`、`runs/job08_corn_genotyping_v41_cluster_consensus_het_refine_primer_cluster/summary.json`
- 报告口径：`runs/job08_version_flankdiscovery_prod_catalog_v1/tuning/eval_fixed.py`
- PRD-05 固定基准定义
