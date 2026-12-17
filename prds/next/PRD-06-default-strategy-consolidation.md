# PRD-06：默认策略收敛与 `template_ssr` 路线加固（DefaultStrategyConsolidation v1）

| 项 | 内容 |
|---|---|
| 状态 | 待评审（P0，PRD-05 之后立即执行） |
| 优先级 | **P0** |
| 范围 | flank 策略选择与默认推荐、PRD-01 轻量组件移植到 `template_ssr`、profile/预设管理、文档与兼容性 |
| 依赖 | PRD-05（统一基准与口径）；可复用 PRD-01 的 `flank_locator`/`flank_reliability`/`boundary_vote` 代码 |
| 预估工作量 | 4–6 人日 |
| 验收目标 | 在固定基准上确定唯一默认推荐 profile 且不劣于 v15（733/743）与 v40（714/724）；`phase_snap`/robust anchor 移植后正向净收益且零正常位点回归；策略/flag 文档清晰、默认关闭路径字节级不变 |

---

## 1. 背景与问题

- 现有 `--flank-discovery` 有 `template_ssr`（默认）、`cluster_consensus`、`prod_catalog_v1`，另有 PRD-01~04 在各自分支/开关上的 `flank-reliability`、`msa-boundary`、`trslice` 等层，策略与 flag 组合爆炸。
- 同口径对比显示：**最简单/既有的 `template_ssr` + `--het-refine true`（v15）达到 733/743（98.65%）**，高于：
  - `template_ssr` + het-refine + primer-cluster（v40）：714/724（98.62%，724 口径）；
  - `cluster_consensus` + het-refine + primer-cluster（v41）：701/724；
  - `prod_catalog_v1` 参数扫描最佳（`h3_pc_cross050/090` 等）：720/743（96.90%）；
  - PRD-01~04：697–703/724（均运行在 `cluster_consensus` lane）。
- 参数扫描（`runs/job08_version_flankdiscovery_prod_catalog_v1/tuning/` 30 组组合）显示 prod_catalog_v1 的 flag 交互复杂且收益仅 ±2 位点，同时 v40 说明 `--primer-cluster-filter true` 在 724 口径下与 v15 的 743 口径不可直接比较，需要同分母 head-to-head。
- PRD-01 中只有少数组件经过独立验证可零回归移植：`phase_snap`（模板 span 相位自洽，原型 `snap_only` 684/723 +2、零回归）与 robust anchor locator（exact+affine、几何/匹配率/偏移门控、歧义拒绝）。其余如逐 read 边界投票移动 flank、无门控 MSA/POA 均已被证明会降低 e2e。

## 2. 目标 / 非目标

### 目标
1. 在 PRD-05 冻结基准上完成以下候选的**同分母、同公共 flags**（`--het-refine true --primer-cluster-filter true --run-id`）head-to-head：
   - `template_ssr`（含/不含 primer-cluster）
   - `cluster_consensus`
   - `prod_catalog_v1` 默认及最佳参数组合（≥2 组）
   - 各 PRD 分支策略（如默认开启的 gated 配置）
   输出决策矩阵：length / het-hom / template_len / truth recall-hard / 分层 / 两 run wall time / 内存。
2. 明确默认推荐 profile，并在 `ssrgt/README.md` 与 CLI help 中固化（例如 `--flank-discovery template_ssr --het-refine true --primer-cluster-filter true` 或评审决定的最优组合）；非推荐策略标注 experimental/legacy 与适用场景。
3. 将 PRD-01 的以下组件移植到 `template_ssr` lane：
   - robust flank anchor locator（默认可按 opt-in flag 启用，阈值沿用 PRD-01：`min_flank_id_frac=0.8`、`min_side=12`、offset 容差）；
   - `phase_snap`（仅非 compound 单 motif 且 `span % unit != 0` 时对齐模板相位，阈值 `og_thr=0.75`）；
   - 统一 canonical repeat-tract 边界规则（不移动 seed 边界，仅统一 floor/trim 实现）。
   必须在固定基准 + truth 上验证净收益与零正常位点回归。
4. 清理策略重命名遗留：确认 `template_ssr`/`cluster_consensus` 与历史 `mode`/`prod_v4t_d7` 的映射、兼容别名或弃用提示；旧 flag 与 PRD-03 catalog flags 的归属文档化。

### 非目标
- 不把 PRD-02 MSA/HMM、PRD-04 POA 或 PRD-03 catalog 设为默认（见 PRD-11/PRD-10）；
- 不引入跨 run 信息做运行时选择/调参；
- 不改分型模型阈值（C 类归 PRD-07）；
- 不做大规模代码重构（归 PRD-10）。

## 3. 方案设计

### 3.1 决策矩阵（固定基准，743 与 920 两口径）

| 候选 | 关键 flags | 预期结论 |
|---|---|---|
| A. `template_ssr` + het-refine | 基线 v15 | 当前最优 733/743 |
| B. A + primer-cluster-filter | v40 | 724 口径下待确认（714/724） |
| C. `cluster_consensus` + het-refine + primer-cluster | v41 | 701/724，whole 637/724 |
| D. `prod_catalog_v1` 默参与最佳参数 | `h3_pc_cross050` 等 | 720/743 |
| E. A + PRD-01 locator（optical） | 新增开关 | 必须 ≥ A 且零回归 |
| F. A + phase_snap | 新增开关 | 必须 ≥ A 且零回归 |
| G. A + E + F | 组合 | 若优于 A 则作为推荐 profile |

每个候选需要保存：calls/flanks/diagnostics、manifest（PRD-05）、决策矩阵一行。

### 3.2 移植清单（来自 PRD-01 分支 `3bdbcb6`）

- `src/flank_locator.rs`：exact substring → affine/edlib fuzzy 回退；`min_flank_id_frac`、`min_side`、双 flank 顺序/非重叠/偏移门控；多 pairing 选最小总编辑距离并拒绝歧义。
- `src/flank_reliability.rs` + `boundary_vote.rs` 的 phase_snap 逻辑：仅非 compound 单 motif、`span % unit != 0`、观测 lattice 一致度低时对齐 span 相位；不改 flank 输出边界。
- `src/normalize.rs` 统一 canonical boundary：确保 consensus/flank/refinement 使用同一函数与 floor 规则。
- 所有新开关默认关闭，关闭时 `template_ssr` 输出 field-for-field 不变（回归测试覆盖）。

### 3.3 默认 profile 管理

- 在 CLI 中支持 profile 预设或一组推荐 flags 的文档化组合（例如 `--profile prod_v1`），输出 manifest 中记录展开后的 flags。
- 不删除已有策略，但 CLI help 标注：`template_ssr`（推荐默认）/`cluster_consensus`（legacy/对照）/`prod_catalog_v1`（实验/特殊 case，详见 PRD-03）。

## 4. 参数默认值

| 参数 | 默认 | 说明 |
|---|---|---|
| `--flank-discovery` | `template_ssr` | 保持现状 |
| `--het-refine` | 推荐 profile 中为 `true`（CLI 默认是否改为 true 需评审；建议通过 profile 开启避免破坏兼容） | |
| `--primer-cluster-filter` | 推荐 profile 中按决策矩阵定 | |
| `--flank-min-id-frac` | 0.80 | 来自 PRD-01 |
| `--flank-min-side` | 12 | |
| `--phase-snap` | false（opt-in，验证后可为 profile 默认 true） | |
| `--phase-snap-og-thr` | 0.75 | |

## 5. 纯 Rust 实现设计

- 复用 PRD-01 已实现的 `flank_locator.rs`、`flank_reliability.rs`、`boundary_vote.rs`（避免重写），仅做与 `template_ssr` 发现流程的接线与参数透传。
- `flanks.tsv`/`calls.tsv` schema 不变；诊断写 sidecar（schema 由 PRD-09 统一）。
- 所有开关关闭时走原代码路径（单测 + 现有 golden 验证）。

## 6. 验证与验收计划

### 6.1 决策矩阵与验收门槛
- 在 PRD-05 固定基准上给出完整矩阵；
- 推荐 profile 在 eval743 上 length ≥ 733/743、het/hom ≥ 739/743；在 all920 上不低于当前最优；
- truth：recall / hard recall / precision_core 不劣于基线（±0）；
- 分层：A 类（弱簇多余 region）和 B1（off-by-1/相位）不一致数相对 v33 下降，且无 C 类以外的新增 regression；
- 移植组件 E/F/G：相对 A 的 fixed/broke 列表必须满足 `broke = 0`（正常位点零回归），净收益 ≥1 位点才可进入推荐 profile；
- 性能：两 run 全量 wall time <2× `template_ssr` 基线。

### 6.2 兼容性
- 默认关闭新开关时，与当前 HEAD 输出字节一致（calls/flanks）；
- 已知历史策略保留可用；重命名兼容性测试。

## 7. 风险与失败场景

1. **口径/flag 组合差异导致误判**：必须通过 PRD-05 固定分母与 flags manifest 复核（v15 是 743 口径且未开 primer-cluster；v40 是 724 口径且开启，二者不可直接比）。
2. **`phase_snap` 在 template_ssr 上行为与 prototype 不同**：该组件原先在 `cluster_consensus`/proto 上验证，template_ssr 的 template 选取规则不同；先测试再推广。
3. **移植引入代码分叉**：从 PRD-01 worktree 分支 cherry-pick 后需清理与 catalog/msa 层的耦合；由 PRD-10 后续统一。
4. **`template_ssr` 在难位点/hard 上不如 catalog**：保留 `prod_catalog_v1` 为 opt-in，并在 PRD-07/08 中处理残余 hard/compound。

## 8. 工作量与实施阶段

| 阶段 | 内容 | 人日 |
|---|---|---:|
| S1 | 用 PRD-05 跑 7 个候选的 head-to-head 决策矩阵 | 1–1.5 |
| S2 | locator + phase_snap + canonical boundary 移植到 template_ssr | 1.5–2 |
| S3 | 回归/truth/性能/隔离审计 + profile/文档 | 1–1.5 |
| S4 | 默认推荐 profile 定稿与评审 | 0.5–1 |
| 合计 | | **4–6** |

## 9. 参考与证据路径

- 各策略结果：`runs/job08_corn_genotyping_v15_flankdiscovery_mode/`、`runs/job08_corn_genotyping_v40_mode_flank_refine_shared/`、`runs/job08_corn_genotyping_v41_cluster_consensus_het_refine_primer_cluster/`
- prod_catalog_v1 扫描：`runs/job08_version_flankdiscovery_prod_catalog_v1/tuning/`（`metrics.txt`、`run_combo.sh`、`eval_fixed.py`）
- PRD-01 实现：worktree commit `3bdbcb6`（`src/flank_locator.rs`、`src/flank_reliability.rs`、`src/boundary_vote.rs`）；文档 `prds/PRD-01-flank-reliability-gating.md`
- 失败分析：`runs/job08_flank_research/failure_analysis/REPORT.md`
- 当前 CLI/默认：`ssrgt/src/cli.rs`、`ssrgt/README.md`
