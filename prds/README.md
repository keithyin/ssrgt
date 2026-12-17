# SSR 精确 flank 发现方案 PRD 索引

日期：2026-12-17  
背景：`ssrgt` 当前 `--flank-discovery prod_v4t_d7`（含 read-feedback refinement）在玉米两 run 数据上 length consistency 约 695/724（v33；all920 866/920），仍有 29 个不一致位点，其中 65.5% 为 flank 驱动（A 类弱簇/同源多余 region 34.5%，B 类边界/相位/复合 31.0%），34.5% 为下游分型模型问题（C 类）。

## 调研汇总（7 个并行调研）

所有调研报告保存在 `runs/job08_flank_research/`：

| 报告 | 核心结论（推荐度） |
|---|---|
| [literature_survey/REPORT.md](../runs/job08_flank_research/literature_survey/REPORT.md) | 外部工具（TRGT/longTR/STRdust/RepeatHMM/TRF/STRling 等）可移植机制；3 个候选方向：稳健 flank 定位+低支持门控、逐 read 边界投票+多 motif 区段化、TR-slice 聚类+POA/分相；16 失败位点验证：23.7% 锚定对需 fuzzy、92.5% fuzzy 落周期 tract、13/53 region 等位边界偏移≥1bp |
| [failure_analysis/REPORT.md](../runs/job08_flank_research/failure_analysis/REPORT.md) | v33 29 个不一致位点根因分类：A 10、B 9、C 10；flank-pair 不对称位点 79.2% 不一致 vs 对称位点 1.4%；低支持 hard 行 21.4% support<0.05；refine 1bp 移动净负收益；建议分层验收标准 |
| [read_boundary_voting/REPORT.md](../runs/job08_flank_research/read_boundary_voting/REPORT.md) | **强推荐但收窄范围**：逐 read 投影 valid_frac≥0.09 门控把 p2 从 716→722/742、all920 831→837、Jaccard 0.9894→0.9925，修 7 个 v33-only 伪重复位点；直接投票移动 flank 会降到 692–715/742，不可取 |
| [msa_changepoint/REPORT.md](../runs/job08_flank_research/msa_changepoint/REPORT.md) | **有条件推荐**：mode lane + MSA 投影 + exact-chain canonicalization + 等位特异 flank：truth recall 0.9995 / hard 1.0 / prec_core 0.9979 / 25bp flank 全等 100%、边界 0bp L/R 99.8%/97.6%，修复 21/29 v33 失败；但 ungated e2e 682–691（口径/模板/lane 翻转 tradeoff），HMM 仅可作置信度（recall 0.62，CI 覆盖 84%/侧） |
| [primer_allele_catalog/REPORT.md](../runs/job08_flank_research/primer_allele_catalog/REPORT.md) | **可选分阶段**：v33 reads 仍保留 primer（99.998% 可修剪）；catalog tract 696/724（修 22 新 21）；catalog 代表+引物 flank truth recall 0.899/hard 0.845/prec_core 0.994；run-local 混合 gate 702/724（修 8 新 1）；LCP/LCS/唯一 k-mer 暴露旧 homology 假自信 65.6%；风险 compound 异常（S09 PM30F 26/96） |
| [graph_poa/REPORT.md](../runs/job08_flank_research/graph_poa/REPORT.md) | **可选窄范围增量**：参考锚定图/POA 原型全量 2.8s（Python 80 workers）；整体与 d7 持平（truth 0.9779 vs 0.9785；e2e 704–706 vs 708）；增量来自同长多单倍型拆分（744 扩增子），恢复 8 个 hard 区域；全量 reads 仅 12.5% 唯一序列 |
| [model_in_loop/REPORT.md](../runs/job08_flank_research/model_in_loop/REPORT.md) | **可选小 PRD**：全量目标函数选边界失败（边界平移不可辨识/过拟合，723 位点 682→334）；门控后 `snap_only`（仅非 compound span 相位自洽修复）684/723（+2）、het/hom 723/723、零正常回归，修复 S03 PM20F、S20 PM33F；`safe_fix` 77 子集 54/77 |

## PRD 列表与建议顺序

| PRD | 定位 | 原型证据亮点 | 风险/依赖 | 工作量 | 优先级 |
|---|---|---|---|---|---|
| [PRD-01 FlankReliability v1](PRD-01-flank-reliability-gating.md) | 稳健 flank 定位（exact+affine、匹配率/几何/偏移门控）+ 逐 read 投影 valid_frac 门控 + weak/hard 置信门槛 + 模板 span 相位自洽 + canonical 边界规则统一 | p2+valid_frac≥0.09：722/742、Jaccard .9925；snap_only：684/723 零回归；修复 7 个 v33-only 位点；23.7% fuzzy 锚定修正 | hard recall tradeoff（strict 过滤 32 个低支持 hard TP，可 soft 标记）；C 类不解决 | 8–12 人日 | **P0，先做** |
| [PRD-02 MsaBoundary v1](PRD-02-msa-canonical-boundary-allele-aware.md) | MSA/gap-compressed 投影 + exact-chain canonical 边界 + 等位特异 flank + 多 motif 区段化/归一化 + 边界后验置信度 | truth recall .9995/hard 1.0/边界 0bp 99.8%/97.6%；修复 21/29；multi-class 297 行/30.8% 扩增子此前被 normalize 跳过 | ungated e2e 下降；50:50 lane 翻转；需 shadow/gated 与模板 lane、下游协同 | 10–15 人日 | P1（影子优先） |
| [PRD-03 AlleleCatalog v1](PRD-03-primer-allele-catalog-unique-flank.md) | primer 端锚定 + whole-amplicon allele catalog + CIGAR/tract 测量 + 跨 allele LCP/LCS/最小唯一 k-mer + run-local hybrid gating | catalog tract 696/724；hybrid gate 702/724（修 8 新 1）；S19 PM07F 两 run 一致；旧 homology 假自信 65.6% | compound 边界异常（S09 PM30F）、目录膨胀、选择乐观需统一管线复核 | 12–13 人日 | P1/P2（可选增量） |
| [PRD-04 TRSliceCluster v1](PRD-04-tr-slice-haplotype-poa-phasing.md) | TR-slice 编辑距离聚类 + POA/迭代 consensus + flank-SNV 单倍型分相 | 恢复 8 个基线漏检 hard（同长多单倍型，744 扩增子）；证明 slice 聚类/consensus 改变可纠 embedding | 整体与 d7 持平；性能/POA 实现成本；truth 口径偏差；仅 gated 增量 | 7–12 人日 | P2（长期可选） |

**建议实施路径**：
1. 先落 **PRD-01**：低风险、直接针对 A 类弱簇与 off-by-1 相位，立刻提升稳定性并建立 diagnostics/valid_frac 接口。
2. **PRD-02** 以 shadow 模式并行开发：先交付多 motif 归一化增强（覆盖 30.8% 扩增子）与边界置信度，再按本 run 缺陷门控接入难位点，需与下游 region-presence/genotyper 协同后再扩大采纳。
3. **PRD-03** 作为结构性/compound/hard 的可选增量（或替代路线），在统一 Rust 管线中验证 hybrid gate 后再决定是否推广。
4. **PRD-04** 仅在仍有同长多单倍型/嵌合 consensus 问题且资源允许时启动 gated 版本。

## 共同硬约束（所有 PRD 必须遵守）
- 每个 run 独立；每个 `(barcode, primer)` 扩增子独立，不跨扩增子/样本/run 共享候选、聚类、投票或过滤统计（仅参考面板 kernel 可共享）。
- 不得使用跨 run 一致性/对称性作为运行时筛选或优化目标（只能离线评估）。
- 生产实现为纯 Rust，不调用外部 CLI/C++/Python 工具；可复用 `rsedlib`、`hp_tr_finder`、`amplicut`、`ssr.rs`、`normalize.rs`。
- `calls.tsv`/`flanks.tsv` 37 列 schema 向后兼容；新诊断写 sidecar/扩展列；开关关闭时现有 `mode`/`prod_v4t_d7` 输出不变。
- 不覆盖已有输出；沿用 `--force` 所有权语义。
- 性能：两 run 全量（1756 扩增子、~61 万 reads）保持同一量级（目标 <2× 现有 flank discovery）。

## 共同验证口径与分层指标
- Truth 集：`runs/job08_flank_methods/e2e/truth_prod_v2_inner/truth/amp_regions.tsv`（3,759 区域/161 hard）与 `runs/job08_flank_validation/truth/amp_regions.tsv`（2,120/199 hard）；`validate_flanks_prod.py` 报 recall/hard recall/precision_core/precision_conservative/跨 run Jaccard。
- 两 run 一致性：`runs/job08_flank_methods/e2e/run_e2e.py` 或 Rust 生产输出 + `runs/job08_corn_genotyping_v3/eval_common.py`；同时报 eval742 与 all920、length 与 het/hom；按 fail/hard/compound/single/低深度分层。
- Flank 专项（failure_analysis 建议）：flank-pair 两 run 对称率（当前 96.7% → 目标 ≥99.5%）、A+B 类不一致 ≤5/724、exact/fuzzy anchor 匹配率、多位置率 ≤5%、边界 motif 污染 ≤1%、weak/hard 行不驱动 compound call。
- 隔离性审计：单扩增子沙箱与全量输出逐字段一致；线程数无关稳定；开发集调参、eval742/all920 固定评估，防止选择乐观。
- 基线参考（v33）：eval724 length 695/724（het/hom 721/724）；all920 866/920 length、909/920 het/hom，54 不一致（16 个 n_regions 不同）；v4 模板基线 eval742 726–728/742；cluster d7 708/742；per-read p2 716/742。

---

## 下一步迭代 PRD（[next/](next/)）

基于 PRD-01~04 实现与评测复盘整理的 P0/P1/P2 后续 PRD（PRD-05 ~ PRD-11），见 [next/README.md](next/README.md)。
