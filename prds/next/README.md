# SSR 精确 flank 下一步迭代 PRD 索引（next）

日期：2026-12-17  
来源：[`prds/README.md`](../README.md) 中 PRD-01 ~ PRD-04 的实现与两 run 评测复盘（见各 PRD §9 证据路径）。

## 本轮复盘的关键事实

固定 743 位点评测口径（`runs/job08_version_flankdiscovery_prod_catalog_v1/tuning/eval_fixed.py`）下：

| 方法 | length consistent | het/hom | template_len | 说明 |
|---|---:|---:|---:|---|
| `template_ssr`(mode) + `--het-refine true`（v15） | **733/743 (98.65%)** | 739/743 (99.46%) | 720/743 (96.9%) | 当前最好 |
| `template_ssr` + het-refine + primer-cluster（v40） | 714/724 (98.62%) | 721/724 (99.59%) | 704/724 (97.2%) | 724 口径 |
| `prod_catalog_v1` 调参最好组合（`h3_pc_cross050/090` 等） | 720/743 (96.90%) | 738/743 (99.33%) | 650/743 | 调参空间 ±2 位点 |
| PRD-01 FlankReliability（`cluster_consensus`） | 703/724 (97.10%) | 720/724 (99.45%) | 637/724 (88.0%) | strict 门控，hard recall 0.94→0.75 |
| PRD-03 AlleleCatalog（`cluster_consensus`） | 702/724 (96.96%) | 719/724 (99.31%) | 637/724 | hybrid shadow 门控 |
| PRD-04 TRSlice（`cluster_consensus`） | 698/724 (96.41%) | 719/724 (99.31%) | 637/724 | |
| PRD-02 MsaBoundary（`cluster_consensus`, shadow） | 697/724 (96.27%) | 719/724 (99.31%) | 637/724 | truth 指标强，e2e 不升 |
| `cluster_consensus` + het-refine + primer-cluster（v41） | 701/724 (96.82%) | 722/724 (99.72%) | 637/724 | 现 `prod_v4t_d7` 路线 |

## 复盘结论 → 下一步 PRD

| 学到的东西 | 下一步 PRD | 优先级 | 预估 |
|---|---|---|---|
| 评测分母在 724/743/742/920 之间漂移，调参存在选择乐观；缺统一固定基准 | [PRD-05 FrozenEvaluationBenchmark](PRD-05-frozen-evaluation-benchmark.md) | **P0** | 2–3 人日 |
| 4 套新算法均未超过 `template_ssr` + het-refine 路线；策略/flag 增殖 | [PRD-06 DefaultStrategyConsolidation](PRD-06-default-strategy-consolidation.md) | **P0** | 4–6 人日 |
| flank 侧已到 98.6%；C 类（下游分型阈值/相位，原 v33 占 34.5%）未解决 | [PRD-07 GenotyperCClass](PRD-07-genotyper-c-class.md) | P1 | 6–9 人日 |
| `whole/template_len` 一致性在 `cluster_consensus` 仅 88%、`template_ssr` 96.9%，与 flank 改动无关 | [PRD-08 WholeLengthConsistency](PRD-08-whole-length-consistency.md) | P1 | 4–6 人日 |
| `valid_frac`、边界置信度、LCP/LCS、flank-pair 对称性是强诊断信号，但散落在 runs/ 脚本里且不可做运行时筛选 | [PRD-09 DiagnosticsObservability](PRD-09-diagnostics-observability.md) | P1 | 4–6 人日 |
| 四套实现共 1.5 万+ 行、几十个 flag、诊断接口互不复用、golden 过期 | [PRD-10 FlankFrameworkConsolidation](PRD-10-flank-framework-consolidation.md) | P2 | 5–8 人日 |
| PRD-02/04 仅在“同长多单倍型/边界难位点”有小范围增量，需触发式复评 | [PRD-11 GatedReevaluationPrd02Prd04](PRD-11-gated-reevaluation-prd02-prd04.md) | P2（按需） | 2–4 人日 |

## 建议实施路径

1. **先做 PRD-05**：冻结 743/all920 基准、统一指标与 manifest，之后所有选择/调参都在同一分母与固定 flags 下比较。
2. **PRD-06 + PRD-08 并行**：确定默认路线（`template_ssr` + het-refine + primer-cluster），把 PRD-01 中零回归的 `phase_snap` / robust anchor locator 移植到该路线；同时拆解 `template_len` 差异来源。
3. **PRD-07** 作为下一轮主收益来源：在冻结基准上重新归因残余不一致位点（v33 的 A/B/C 分类已不适用于 v15 残余 10 个），针对近 50:50 hom/het、adjacent minor、multi-region phasing 修复。
4. **PRD-09** 贯穿全程：先输出 run-local 诊断与离线对比报告，不做运行时跨 run 门控。
5. **PRD-10/11** 在收益收敛后收拾工程面与按条件复评实验性方法。

## 共同硬约束（延续 PRD-01~04）

- 每个 run 独立；每个 `(barcode, primer)` 扩增子独立，不跨扩增子/样本/run 共享候选、聚类、投票或过滤统计。
- **不得使用跨 run 一致性/对称性作为运行时筛选或优化目标**，仅允许离线评估（PRD-09 的跨 run 对比工具必须是独立离线脚本，不得被主程序调用）。
- 生产实现为纯 Rust，不调用外部 CLI/C++/Python 工具；可复用 `rsedlib`、`hp_tr_finder`、`amplicut`、`ssr.rs`、`normalize.rs`。离线评测/报告脚本可用 Python，但需版本化入库。
- `calls.tsv`/`flanks.tsv` 37 列 schema 向后兼容；新诊断写 sidecar/扩展列；开关关闭时现有 `template_ssr`/`cluster_consensus`/`prod_catalog_v1` 输出不变。
- 不覆盖已有输出；沿用 `--force` 所有权语义。
- 性能：两 run 全量（1756 扩增子、~61 万 reads）保持同一量级（目标 <2× 现有 flank discovery）。
- 开发集调参、固定集评估；每次参数/代码变更记录 `git_sha + binary_sha256 + flags + 数据版本`。
