# PRD-11：PRD-02/04 条件式门控复评（GatedReevaluationPrd02Prd04 v1）

| 项 | 内容 |
|---|---|
| 状态 | 待评审（P2，按触发条件启动） |
| 优先级 | P2（按需；未触发则归档不做） |
| 范围 | 评估 PRD-02 MsaBoundary 与 PRD-04 TRSlice 是否仅在 run-local 缺陷子集上 gated 接入有净收益，或应当归档 |
| 依赖 | PRD-05（固定基准）、PRD-06（默认 profile）、PRD-07/08（残余难位点归因）、PRD-09（诊断用于缺陷检测） |
| 预估工作量 | 2–4 人日（仅评估；若触发集成另加 2–4 人日） |
| 验收目标 | 给出明确的保留/归档决策：若触发，gated 子集上净修复 ≥3 个位点且正常位点零回归；若不触发，形成书面归档记录并标注相关 flag 为 experimental/移除 |

---

## 1. 背景与问题

- 本轮实现与评测显示：
  - **PRD-02 MsaBoundary**（`34be7c1`）在 truth 指标上很强（prototype：recall 0.9995 / hard 1.0 / precision_core 0.9979；v33 29 不一致修 21），但 ungated e2e 下降（eval742 682–691），Rust shadow 默认在 `cluster_consensus` lane 上为 697/724（719/724 het），`template_len` 637/724；multi-motif/compound 占 30.8% 扩增子，但直接替换会损害一致性。
  - **PRD-04 TRSlice**（`5d4d3a9`）在同长多单倍型/compound-hard 子集可恢复 8 个基线漏检 hard（如 S14 PM05F、S15 PM13F），但整体与 d7 持平；Rust 默认在 `cluster_consensus` lane 为 698/724，无整体收益。
  - 二者均未超过 `template_ssr` + het-refine（v15：733/743）。
- 当前问题：这些代码/flag 保留在主线中但默认不启用，维护与理解成本高（见 PRD-10）。需要明确触发条件，决定是否值得在难位点子集上 gated 使用，还是归档。

## 2. 触发条件（必须同时满足才启动）

1. PRD-06 确定默认 profile 后，PRD-05 固定基准上仍有 **≥5 个** 残余不一致位点属于以下类型之一：
   - 同长多单倍型/嵌合 consensus（TRSlice 目标）；
   - 复杂 compound/multi-motif 边界或等位特异边界（MSA 目标）；
   - truth 集中 hard/compound 召回不足的位点（以 truth 级指标复核）；
2. PRD-07/08 的再归因表明这些位点不是分型阈值/模板选取问题，且 run-local 可检测的缺陷信号（PRD-09 QC 字段，如多峰/compound/低 exact anchor）能在单扩增子内识别（不依赖跨 run）；
3. 资源允许（工作量 <4 人日评估）。

若不满足：直接归档并在 PRD-10 中将对应策略/flag 标为 experimental 或移除，文档记录结论与证据。

## 3. 方案（若触发）

### 3.1 评估流程
1. 在固定基准与默认 profile 上，利用 PRD-09 QC 诊断定义 run-local gating 子集（例如：`compound=true` 或 `multi_haplotype_flag=true` 或 `boundary_multimodal=true`），两 run 各自独立判定；
2. 在该子集上分别以 shadow/gated 模式运行 PRD-02 MsaBoundary 与 PRD-04 TRSlice（复用现有 `--flank-boundary-layer` / `--flank-discovery prod_trslice_v1` 等开关），与默认 profile 对比：
   - 子集内 length / het-hom / template_len 修复与弄坏明细；
   - 全量指标不回归（fixed/broke）；
   - truth recall / hard recall / precision_core；
   - 性能（仅子集运行，整体 overhead <1.2×）；
3. 明确 gated 条件（默认关闭，profile 显式开启）。

### 3.2 保留/归档标准
- **保留**：gated 子集净修复 ≥3 位点、`broke = 0`、全量指标不降、truth 不降、性能达标；
- **归档**：否则停止使用；PRD-10 中将代码标记 experimental 或移除，文档保留评测记录。

## 4. 参数默认值

| 项目 | 默认 |
|---|---|
| PRD-02 `--flank-boundary-layer` | `off`（若保留 gated 亦仅 opt-in profile） |
| PRD-04 `--flank-discovery prod_trslice_v1` | 不使用（显式策略选择） |
| 缺陷门控阈值 | 由 PRD-09 诊断字段与 dev/held-out 验证确定 |

## 5. 纯 Rust 实现设计

- 评估阶段不改代码；若触发保留需确保 gated 路径仅在单扩增子诊断内决策，不读取跨 run 文件；
- 复用现有 PRD-02/04 实现与诊断输出（`trslice_diagnostics`、boundary diagnostics），对接 PRD-09 schema。

## 6. 验证与验收计划

- 触发条件审计记录（固定基准残余位点清单 + 类型 + run-local 可检测性）；
- 若评估：子集/全量/truth/分层/性能结果表 + 决策记录；
- 若归档：PRD-10 清理项确认、文档结论、相关测试保留或调整。

## 7. 风险与失败场景

1. **再次出现选择乐观**：gating 子集必须在 dev 上定义、held-out 报告；不得根据两 run 一致性反向定义运行时 gating。
2. **truth 口径偏差**：`truth_prod_v2_inner` / `truth` 自身可能嵌合（PRD-04 风险已记录，如 S18 PM08F、S09 PM14F），需人工复核案例，不能仅凭 truth hard 提升判定。
3. **范围蔓延**：本 PRD 仅限评估/门控，不重新开发算法；不达标即归档。

## 8. 工作量与实施阶段

| 阶段 | 内容 | 人日 |
|---|---|---:|
| S1 | 触发条件审计（在 PRD-07/08 后执行） | 0.5–1 |
| S2 | gated 子集评估（若触发） | 1.5–3 |
| S3 | 决策、文档、交 PRD-10 清理 | 0.5 |
| 合计 | | **2–4**（未触发则 ≤1） |

## 9. 参考与证据路径

- PRD-02：`prds/PRD-02-msa-canonical-boundary-allele-aware.md`、commit `34be7c1`、`runs/job08_prd02_msa_boundary_eval/summary.json`、`runs/job08_flank_research/msa_changepoint/REPORT.md`
- PRD-04：`prds/PRD-04-tr-slice-haplotype-poa-phasing.md`、commit `5d4d3a9`、`runs/job08_prd04_trslice_eval/summary.json`、`runs/job08_flank_research/graph_poa/REPORT.md`
- 固定基准与指标：`prds/next/PRD-05-frozen-evaluation-benchmark.md`
- 诊断字段：`prds/next/PRD-09-diagnostics-observability.md`
