# PRD-01：Flank 可靠性门控与边界自洽修复（FlankReliability v1）

| 项 | 内容 |
|---|---|
| 状态 | 待评审 / 建议优先落地（Phase 1） |
| 优先级 | P0 |
| 范围 | `ssr_region_ml_rs` 的 `prod_v4t_d7` flank 发现与测量前置校验，不改分型模型 |
| 依赖 | 无；可与 PRD-02/03 并行设计，但先于它们合入以建立可靠性基线与诊断字段 |
| 预估工作量 | 8–12 人日（含两 run 全量验证与回归） |
| 验收目标 | eval742 length consistency ≥ 现有 v33（约 707/742）且力争 ≥ 720/742；all920 不降；truth recall 不降、hard recall 按门控模式有明确取舍说明；无正常位点回归、无隔离性泄漏 |

---

## 1. 背景与问题定义

当前生产 `--flank-discovery prod_v4t_d7`（`src/flank.rs`，含工作区未提交的 read-feedback refinement）+ stage-2 normalize（`src/normalize.rs`）在玉米两 run 数据上的现状：

- v33 输出：724 个可评估位点中 **695/724** length consistent（29 个不一致），**721/724** het/hom consistent；all920 口径 866/920 length、909/920 het/hom（54 个不一致，其中 16 个是 `n_regions` 不同）。
- 失败归因（`runs/job08_flank_research/failure_analysis/REPORT.md`）：
  - **A 类 run 特异多余 region：10/29（34.5%）**。其中 A1 短/低拷贝 SSR 仅单 run 弱簇检出 7 个（如 S18/S21 PM34F、S01 PM07F）；A2 同源/模糊锚定 extra region 3 个（S01 PM27F l0 精确锚仅 5/294、模糊 294/294；S01 PM33F l0、S04 PM33F l0）。
  - **B 类边界/相位/复合：9/29（31.0%）**。off-by-1（S09 PM01F、S09 PM22F、S11 PM27F）、off-by-2/3（S04 PM21F、S09 PM05F、S21 PM20F）、邻接 SSR 并入（S09 PM30F l1）、compound/参考等位切换（S14 PM05F、S19 PM07F）。
  - **C 类 flank 逐字相同、下游模型阈值：10/29（34.5%）**（S03 PM20F、S09 PM13F/S09 PM33F、S19 PM08F、S20 PM33F、S17 PM15F 等）。本 PRD 不处理 C 类，但需在验收中分层统计，避免把模型上限误判为 flank 失败。
- 强相关性证据：724 个位点中 24 个位点两 run flank-pair 集合不对称，其中 **19 个不一致（79.2%）**；700 个对称位点仅 10 个不一致（1.4%）。run-unique flank 行 55/3115（1.8%），其中 weak/hard 占 20% vs 共享行 2%。
- 其它专项统计（`runs/job08_flank_research/literature_survey/REPORT.md`，16 个失败/hard 位点 53 region、12,236 read-region pairs）：
  - 双 flank 锚定 11,683（95.5%），其中 23.7%（2,767）至少一侧需 fuzzy 锚定，fuzzy 锚定中 92.5% 落在周期 tract；
  - 存在等位间边界偏移 ≥1bp 的 region 13/53（24.5%）；同长度边界双峰 4/53；
  - 低支持 hard 行：run1 42 个 hard 行中 9 个（21.4%）support_frac < 0.05，所在位点 4/9 跨 run 不一致；
  - v33 1836/1861 区域行中 297（16.0%）含多个 primitive motif class，现有 normalize 直接跳过；边界紧邻 motif 污染行在失败位点明显更高（10.3% vs 5.2%）。
- 现有 read-feedback refinement 的副作用：v33 vs v25 改动 136/135 行，一致性 696→695，修好 3 个但新造 5 个边界失败（S04 PM21F、S09 PM22F、S09 PM30F、S11 PM27F、S21 PM20F）；refined 行无条件禁用 stage-2 normalize，导致失去 normalize 对 S19 PM08F 的修复；且 `span % unit != 0` 的模板相位缺陷在 v33 占 5.8%（108/1861），可直接导致 S03 PM20F 一类失败（`span` 21 vs 31，unit=4）。

**核心判断**：当前最确定、低风险、可立即兑现的收益不是换一套新共识算法，而是：

1. 用**逐 read 投影支持度**区分“anchor 存在”与“真实 SSR 存在”，抑制弱簇/伪重复导致的 run 特异 region；
2. 用**稳健 flank 定位 + 几何/偏移门控**代替易碎的精确子串与宽松 edlib 锚定；
3. 用**统一 canonical repeat-tract 边界规则**和**模板 span 相位自洽**修复 off-by-1 / 相位错位；
4. 建立可靠的诊断/门控输出，为 PRD-02/03 提供金标准接口。

---

## 2. 目标 / 非目标

### 目标
1. 在保持 per-run、per-amplicon 严格独立前提下，将 A 类（弱簇 extra region）与 B1/B2（off-by-1/相位）失败显著减少。
2. 提供可配置的候选可靠性判定（suppress / mark-low-confidence / keep），默认可选保守模式，不破坏现有 calls.tsv/flanks.tsv schema。
3. 引入模板 span 相位自洽修复（`phase_snap`），在真实数据上门禁验证零正常回归。
4. 输出扩展诊断（不改 37 列必填语义；可放 sidecar diagnostics 或可选列），供后续 PRD-02/03 使用。

### 非目标
- 不重写 consensus/聚类算法（PRD-04）、不引入 primer-end allele catalog（PRD-03）、不引入 MSA/多 motif HMM（PRD-02）。
- 不修改 `genotype.rs` 分型决策阈值（C 类问题单独立项）。
- 不使用任何跨 run 信息（不得用两 run 一致性/对称性做运行时过滤；仅作离线评估）。
- 不默认开启“逐 read 投票移动 flank”——证据显示会破坏下游锚定校准（见 §3.4）。

---

## 3. 方案设计

### 3.1 总体流程

```
per (run, barcode, primer) amplicon:
  reads = accumulate_q20_reads()
  candidates = discover_prod_v4t_d7(reads)        // 现有 phase A/B
  for each candidate region:
    (A) 稳健 flank 定位/校验 (flank_locator):
        exact 子串 -> 失败回退 affine/半全局对齐
        匹配率 >= min_flank_id_frac
        双 flank 顺序/非重叠/最小侧翼长度/相对预期偏移门控
        multiple pair -> 最小总编辑距离 + 几何一致
    (B) 逐 read 投影观测 (boundary_vote):
        anchor 定位 [l, r)
        per-read SSR instance (hp_tr_finder 优先；单 motif class 时 canonical tract 回退)
        统计 valid_frac = n_valid_reads / n_anchored
        (可选) 边界偏移后验 mu_l/mu_r/conf_l/conf_r/multimodal
    (C) 候选可靠性裁决 (decide):
        weak/hard/allele_weak -> 需要更强支持门限
        valid_frac < threshold -> suppress（strict）或 mark（soft）
        边界歧义/多峰 -> KeepSeed（保守保留 seed flanks）+ 标记
    (D) 模板 span 相位自洽 (phase_snap):
        仅非 compound 单 motif 且 span%unit!=0 且观测 lattice 一致度低 -> 对齐 span 相位
    (E) 输出 flanks.tsv (37 列兼容) + diagnostics sidecar
```

### 3.2 稳健 flank 定位（来自 TRGT 机制与失败案例）

- 每侧以现有 25bp flank 作为 proximal piece（内部可临时从 consensus 取更长的 40–60bp 上下文做校验，输出 flank 仍为 25bp）。
- **定位**：先精确子串；失败后使用 affine 半全局/`rsedlib` infix（建议仿 TRGT mismatch/gap 打分，或保持 edlib 但收紧 k 并按匹配数门控）。要求匹配碱基数 ≥ `min_flank_id_frac * flank_len`（默认 0.8，可配 0.7/0.75/0.8）。
- **双 flank 几何门控**：
  - 左 flank 终止位置 ≤ 右 flank 起始位置，不重叠；
  - read 两端最小延伸（如 `min_side = 12` 或按 flank 长度 0.5×）；
  - 多个合法 pairing 时，要求 inter 长度范围合法、inter 左右边界相对 consensus 预期偏移在容差内（默认 `±12bp` 或 `±max(12, 3*unit)`）、总编辑距离最小；
  - 超容差/无稳定 pairing → 标记 `ambiguous`，不用于移动/新增 region（针对 S09 PM33F +31bp spacer、S01 PM27F 右锚高编辑距离等）。
- **历史问题对照**：v33 使用 12bp 精确子串 + 19bp edlib(k=25%)，导致模糊锚定把弱簇 region 错误映射到主 reads（S01 PM33F l0 精确锚 213/216 但主 reads 锚间 28bp 非纯 motif；S04 PM33F l0 模糊 564/567 左锚 1 edit）。

### 3.3 逐 read 投影支持度（valid_frac，核心门控）

来自 `runs/job08_flank_research/read_boundary_voting/REPORT.md` 的已验证结论：

- 对候选 seed flank pair，按与 `measure.rs` 相同的 anchor 约定定位每条 read 的 `(l, r)`（flank 25bp、anchor_len 24、pad 6 → 实际 19bp，k=0.25）。
- 每条 read 取 SSR 边界观测 `[st, en]`：
  - 优先用该 read 上 hp_tr_finder（v09 等价 Rust finder，单位 2–6、≥3 copies、dedupNested）与 `[l, r)` 重叠最大的 instance；
  - 若为单一 primitive motif class，允许 `normalize::find_canonical_tract` 作为缺失 read 的 fallback（purity≥0.75、≥2 units）；
  - multi-class/compound 区域只用 hp 语义观测，避免 canonical tract 过扩（单独使用 canonical tract 会改变 456/3760 行偏移，不可作主观测源）。
- **valid 判定**：观测到的 SSR 满足现生产最小定义（span ≥ max(6, 3*unit)、purity ≥ 0.75，或 hp instance 本身满足）。
- `valid_frac = n_valid_reads / max(1, n_anchored)`。同时记录 `n_anchored`、`n_valid_reads`、`support_frac`、`anchor_frac`、`cluster_reads`。
- **门控规则**（首期建议）：
  - 仅对 `ref_detected=0` / `hard` / `allele_weak` / `cluster_support` 低（如 ≤7）的候选启用严格门控；
  - `valid_frac < 0.09–0.10`（平台期 0.09–0.12）或 `n_valid_reads < max(3, …)` 时：strict 模式 suppress 该行；soft 模式保留但标记 `flank_confidence=low` 并**不允许其单独驱动 compound 求和 / n_regions 变化**（需单独设计下游接口或直接降级为不输出，首期采用 suppress 更简单）。
  - `ref_detected=1` 且支持充分的常规区域只做几何校验，不因 valid_frac 误杀。
- 证据（p2 候选池 3,760 行，独立可部署）：
  - 无门控：recall 0.9707 / hard 0.9379 / prec_core 0.9951 / Jaccard 0.9894 / eval742 length 716/742 / all920 831/874；
  - `valid_frac≥0.09`：recall 0.9628 / hard 0.7516 / prec_core 0.9951 / Jaccard 0.9925 / eval742 **722/742** / all920 **837/874**；
  - 固定 7 个原本不一致位点（S01 PM07F/PM27F/PM33F、S04 PM33F、S06 PM32F、S09 PM33F、S18 PM34F），仅新引入 1 个（S23 PM33F）；
  - 被过滤 34 行中 32 行是 hard TP（低支持伪重复/稀有 hard 定义），1 rejected、1 novel；即 **hard recall 损失是显式代价**，需产品确认取舍（默认建议：高深度/weak 候选严格门控；低深度/明确真值面板可 soft mark）。
- 与 v33 的互补性：p2+gate 与 v33 在 724 位点上分别 705/724 与 695/724，共有失败仅 5 个（S03 PM20F、S04 PM09F、S14 PM05F、S17 PM15F、S22 PM30F）；门控直接修复 v33-only 7 个低支持伪重复位点，可与现有 stage-2 normalize / het-refine 组合验证。

### 3.4 逐 read 边界投票与保守回退（接口预留，默认不移动 flank）

- 复用投影观测计算离散边界偏移后验：观测模型 `p(δ|μ) ∝ [(1-π)·Laplace(δ-μ; b) + π/(2W+1)]^w`，W=14、b=1.0、π=0.15、零偏移先验 0.02；输出 `mu_l/mu_r`、`conf_l/conf_r`、`near_support`、`multimodal`、按 tract 长度类（≥3 reads、≥15% 权重）的 class 统计。
- **经验结论**：任何非 seed 边界移位（pooled/mode/longest/envelope/targeted shift）在当前下游校准下都会使 e2e 降到 692–715/742，Jaccard 降至 0.983–0.990；而边界置信度 `conf` 作为候选存在门控也有害（conf≥0.5 → 700/742）。因此：
  - 默认 `boundary_policy = keep_seed`；边界移位作为显式实验开关默认关闭；
  - 仅输出 stats 与 `multimodal` 标记，供 PRD-02 联合建模使用；
  - 质量加权在 Q20 CCS 数据上仅改变 4/3760 行，默认关闭，可配置。

### 3.5 模板 span 相位自洽修复（phase_snap）

来自 `runs/job08_flank_research/model_in_loop/REPORT.md` 的干净正收益：

- 触发条件（全部满足才修）：
  - 非 compound、单 primitive motif class；
  - `span % unit != 0`（模板 span 相位缺陷）；
  - 观测主峰 lattice 一致度 `og < 0.75`（`og = P((l - span) mod unit == 0)` 或 genotype `auto_grid` 的 on-grid fraction 低）；
  - 改动只调整模板 span/参考等位基因相位，不移动 flank 字符串本身。
- 做法：取观测直方图主峰/主峰 lattice 的相位 `((mode - span) mod unit)` 最近代表，得到 `span_used` 与观测 lattice 对齐；保证 `span_used ≥ min_ssr_len`。
- 证据：全量 723 位点 `snap_only` 得到 **684/723 length（+2）**、**723/723 het/hom（+2）**，修复 S03 PM20F（两 run 均调用 21）与 S20 PM33F（两 run 均 40），compound 419/419、single 207/207、hard 52/52 **零回归**。更激进的 `safe_fix`（条件周期边界修复 + lattice 平移）在 77 位点子集 54/77 vs 51/77，但全量 682/723（修 4 破 4），首期不启用。
- 注意：该原型在 Python raw harness（无 Rust stage-2 normalize / het_refine）测得，合入时需在 Rust 生产管线复核 S03 PM20F 的 normalize 分支；`refined` 行不要无条件关闭 stage-2 normalize（当前 v33 改动导致 normalize 修复能力丢失）。

### 3.6 统一 canonical repeat-tract 边界规则

针对诊断结论“1bp 级 refine 新造失败多于收益”和“边界 motif 污染”：

- 将 consensus/flank 边界提取、read-feedback refine、normalize 的 canonical tract 查找收敛到同一套纯函数与 floor 规则（至少保证：只输出完整 motif 单位；不把 flank 侧 1–3bp motif/pad 残留吞入 region；`span % unit` 语义一致）。
- 首期建议：**停用/降级 v33 的 read-feedback 1bp 边界移动**（或只保留对等位间真实边界偏移的显式处理，见 PRD-02），因为 v33 refine 在 v25 基础上净 -1 且新造 5 个边界失败；保留其偏移观测作为诊断。
- 现有 `flanks.tsv` 37 列保持兼容；诊断字段（valid_frac、mu/conf、multimodal、anchor 模式等）写入 `--diagnostics` JSONL 或独立 sidecar TSV，不改变主输出 schema。

---

## 4. 参数默认值与配置

| 参数 | 默认 | 说明 |
|---|---:|---|
| `min_flank_id_frac` | 0.8 | 模糊锚定最低匹配比例（TRGT 风格；可配 0.7） |
| `min_side` | 12 | read 两侧最小延伸（可配 0.5×flank_len） |
| `max_boundary_offset` | ±max(12, 3*unit) | 候选 inter 相对 consensus 预期偏移容差 |
| `valid_frac_min` | 0.09 | 平台期 0.09–0.12；可按数据调整 |
| `valid_min_reads` | 3 | 最低有效 SSR reads |
| `gate_scope` | weak_hard_only | 仅 ref_detected=0/hard/allele_weak/低 cluster 支持候选启用硬门控 |
| `gate_mode` | suppress (可配 mark) | suppress 或仅标记低置信（后者配合下游禁用 compound 贡献） |
| `hp_min_copies` / `min_ssr_len` / `min_purity` | 3 / 6 / 0.75 | 与生产定义一致 |
| `boundary_policy` | keep_seed | 默认不移动 flank；实验开关可测 shift/rescore |
| `phase_snap` | true | 仅非 compound 单 motif；触发条件见 3.5 |
| `og_thr` | 0.75 | lattice 一致度阈值 |
| `quality_weight` | false | Q20 数据增益可忽略（4/3760） |
| `refine_1bp_enable` | false | 首期关闭 v33 1bp read-feedback 移动；保留诊断 |

CLI 建议新增开关（保持旧行为可通过 `--flank-reliability-mode legacy` 复现）：
- `--flank-reliability-mode {legacy,strict,soft}`（默认评审后确定，初始 `soft` 或 `strict` 通过 A/B 选择）
- `--valid-frac-min <f64>`、`--flank-min-id-frac <f64>`、`--phase-snap <bool>`、`--boundary-policy <keep_seed|shift>`、`--boundary-diagnostics <path>`

---

## 5. 纯 Rust 实现设计

### 5.1 模块与接口

| 模块 | 职责 | 关键结构/函数 |
|---|---|---|
| `src/flank_locator.rs`（新增） | 稳健 flank 定位与几何/偏移门控 | `FlankHit`, `PairHit`, `locate_pair(read, lf, rf, cfg) -> Option<PairHit>`；精确快路径 + edlib/affine 回退；`offset_score`、`is_ambiguous` |
| `src/boundary_vote.rs`（新增） | 逐 read 观测、投影、valid_frac、边界后验/类统计 | `BoundaryConfig`, `BoundaryObservation`, `LocusBoundaryStats`, `observe_reads`, `vote`, `decide(seed, stats, cfg) -> KeepSeed|Suppress|Mark` |
| `src/flank.rs`（修改） | 接入 locator/gating/phase_snap、诊断输出；收敛 refine 逻辑 | `Accepted` 增加 stats；`discover_prod_v4t_d7` 输出前裁决；旧行为由配置/feature 控制 |
| `src/normalize.rs` / `src/measure.rs`（修改） | 统一 canonical tract 边界函数与 floor 规则；修正 refined 行禁用 normalize 的问题 | 抽出共享 `canonical_boundary(...)`；保持 `counts_raw/ext/adj/vec_counts` 语义 |
| `src/cli.rs` / `src/pipeline.rs`（修改） | 新增开关与 diagnostics 写入 | 配置结构体默认值 = legacy 行为，确保现有测试不变 |

- 复用：`ssr::find_ssr_hits_v09`（逐 read SSR 命中）、`rsedlib::edlib_align`、`normalize::find_canonical_tract`（fallback）、`measure.rs` anchor 约定。无新增 C/C++ 依赖。
- 并行：沿用 pipeline 的 per-amplicon rayon 并行；所有统计仅在单扩增子内计算，无跨扩增子/跨 run 共享；确定性排序与固定网格避免浮点归约顺序影响。
- 复杂度：每 read 2 次 anchor edlib + 每观测 O(2W+1) 枚举（W=14 → 29 格）；原型 Python 全量 3760 行 ~3.1s wall / ~118s CPU（48 workers）；Rust 预计同量级或更快（<1s CPU 级），内存每扩增子 <1MB。

### 5.2 伪代码（核心裁决）

```
for amp in amplicons (strictly isolated):
  reads = load()
  cands = discover_prod_v4t_d7(reads)
  hits_by_read = find_ssr_hits_v09_per_read(reads)
  out = []
  for c in cands:
    pair_ok, anchor_mode = locate_pair_all_reads(c, reads)
    stats = vote(reads, hits_by_read, c, cfg)
    if is_weak_or_hard(c) and stats.valid_frac < cfg.valid_frac_min:
        if cfg.gate_mode == Suppress: continue
        else: c.flags |= LOW_SUPPORT
    if cfg.phase_snap and is_single_motif_non_compound(c):
        c.span_used = phase_snap_if_needed(c, stats, cfg)
    c.stats = stats
    out.push(c)
  write flanks.tsv(out); write diagnostics(out.stats)
```

---

## 6. 验证与验收计划

### 6.1 指标（分层报告，禁看总平均）
- **flank 质量**：truth recall / hard recall / precision_core / precision_conservative / 跨 run Jaccard（`runs/job08_flank_methods/e2e/validate_flanks_prod.py`，truth 两套：`truth_prod_v2_inner` 3759/161 和 `runs/job08_flank_validation/truth/amp_regions.tsv` 2120/199）。
- **端到端**：eval742 与 all920 length / het-hom consistency（`runs/job08_flank_methods/e2e/run_e2e.py` 或 Rust 生产输出 + `runs/job08_corn_genotyping_v3/eval_common.py`），并按类分层：v33 29 个 mismatch、161 hard、compound、single 正常、低深度 <100 reads。
- **诊断分层指标**（failure_analysis 建议）：两 run flank-pair 对称率（当前 96.7%，目标 ≥99.5%）、A+B 类不一致数量（目标 ≤5/724）、exact/fuzzy anchor p10 ≥0.8、多位置率 ≤5%、边界 motif 污染 ≤1%、weak/hard 行不得驱动 compound call。
- **隔离/确定性**：单扩增子沙箱输出与全量逐字段一致；线程数变化输出 bitwise 稳定；不读取其他 run/扩增子。
- **性能**：两 run 全量 wall time 不显著劣化（目标 <2× 当前 flank discovery，40 worker 秒级）。

### 6.2 验收门槛
- 默认配置下：eval742 length consistency 不低于当前生产 v33（~707/742），目标 ≥720/742；all920 不降；het/hom 不降；
- truth recall 不低于 v33/cluster 基线（≥0.9675 / ≥0.9785 视候选来源），hard recall 下降需在 PRD 中明确阈值与产品确认（valid_frac strict 会损失约 32 个低支持 hard TP；soft 模式只标记不删除时 hard recall 保持）；正常位点类别零回归；
- 无隔离性泄漏；单测 golden fixtures 覆盖：S01 PM07F/PM27F/PM33F、S04 PM33F、S06 PM32F、S09 PM33F、S18 PM34F、S09 PM01F、S09 PM22F、S11 PM27F、S03 PM20F、S20 PM33F、S09 PM33F l1（+31bp spacer）、S09 PM30F l1。
- 消融：seed vs +locator、vs +valid_frac、vs +phase_snap、valid_frac hp vs canonical fallback、gate strict/soft、quality on/off。

### 6.3 与现有管线组合验证
- 首期需在独立分支/输出目录将本 PRD 接入完整 Rust 管线（含 `--het-refine true --primer-cluster-filter true`、stage-2 normalize），对比 v33/v25/v26 与 v4 模板基线；验证 `refined` 行恢复 stage-2 normalize 后的净收益。
- 阈值只可在开发位点集合上调参，再在固定 eval742/all920 上报结果；不得用两-run 一致性做运行时特征。

---

## 7. 风险与回退

1. **hard recall 与一致性的取舍**：valid_frac 门控会删除低支持 hard truth 区域（S01 PM07F c2、S04 PM33F r0 等）。缓解：仅 weak/hard 触发、可配 soft mark、阈值 0.09 平台期、低深度数据单独策略；需产品确认。
2. **模糊锚定被收紧后漏锚真实等位**：min_flank_id_frac 0.8 可能拒绝 allele-specific SNP/indel 附近的真实 read。缓解：阈值可配、保留几何校验 fallback、诊断记录拒绝原因、与 PRD-02 allele-aware flank 衔接。
3. **phase_snap 对 partial motif 误判**：仅单 motif 非 compound、且 og 缺陷时触发；S22 PM01F 等单边改动案例要求两 run/本扩增子内证据一致（如主峰 on-grid 明显、support 高），必要时增加二次确认或只对 og 极低（<0.5）触发。
4. **C 类模型问题无法通过本 PRD 解决**（占 34.5%）：需在验收中明确不承诺 C 类；后续单独立项 genotyper（近 50:50 hom 歧义、adjacent minor 阈值、multi-region phasing）。
5. **停用 v33 refine 可能回退其修好的 3 个位点**（S01 PM40F、S03 PM03F、S17 PM10F）：通过诊断确认这 3 个由哪条路径修复（normalize 恢复/边界规则），必要时以白名单/条件触发保留。
6. **性能**：逐 read hp 扫描需复用 Rust finder 并按扩增子并行；同扩增子多候选时复用 read 级 hit 缓存，避免 O(n_candidates × n_reads) 重复扫描。

---

## 8. 实施阶段与工作量

| 阶段 | 内容 | 人日 |
|---|---|---:|
| M1 | `flank_locator` + 几何/偏移门控 + 单测/golden | 2–3 |
| M2 | `boundary_vote`（逐 read 观测、valid_frac、stats）+ 接入 `flank.rs` + diagnostics | 2–3 |
| M3 | phase_snap + canonical boundary 统一 + 停用/条件化 1bp refine + normalize refined 行修正 | 2–3 |
| M4 | 两 run 全量 Rust 验证（truth/e2e/分层/消融/隔离/性能）+ 调参/文档 | 2–3 |
| 合计 | | **8–12** |

---

## 9. 参考与证据路径

- 诊断：`runs/job08_flank_research/failure_analysis/REPORT.md`（及 `v33_mismatch_classification.tsv`、`v33_anchor_stats.txt`、`v33_sequence_evidence.txt`、`v25_v26_normalize.txt`）
- 逐 read 投影支持与边界投票：`runs/job08_flank_research/read_boundary_voting/REPORT.md`（results/val、results/e2e 下各变体）
- 外部机制（TRGT flank locator / impurity gate 等）：`runs/job08_flank_research/literature_survey/REPORT.md`（validate_mechanisms.py 及 validation_*）
- 相位自洽修复：`runs/job08_flank_research/model_in_loop/REPORT.md`（`full_consistency.json`、`subset_consistency.json`）
- 基线数据与报告：`runs/job08_corn_genotyping_v33_prod_v4t_d7_flank_refine_uniform/`、`runs/job08_flank_methods/REPORT.md`、`runs/job08_flank_validation/VALIDATION.md`、`runs/job08_corn_genotyping_v3/REPORT.md`
- 代码：`ssr_region_ml_rs/src/flank.rs`、`src/measure.rs`、`src/normalize.rs`、`src/ssr.rs`、`src/cli.rs`、`src/pipeline.rs`
