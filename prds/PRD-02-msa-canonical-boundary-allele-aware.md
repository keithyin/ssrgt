# PRD-02：MSA/Gap-Compressed 精确边界、allele-aware flank 与多 motif 区段化层（MsaBoundary v1）

| 项 | 内容 |
|---|---|
| 状态 | 待评审（Phase 2，作为高保真边界/难位点层，需与模板 lane / 分型层协同） |
| 优先级 | P1（实验/影子模式优先，不建议直接替换默认 flank 管线） |
| 范围 | `prod_v4t_d7` 之后/旁路的边界发现、allele-aware flank、compound/多 motif 归一化、边界置信度诊断 |
| 依赖 | PRD-01（locator + valid_frac/stats 接口）；若并行开发可共用内部模块 |
| 预估工作量 | 10–15 人日（核心 6–10 人日 + 多 motif/集成 + 验证） |
| 验收目标 | 影子模式 truth recall ≥0.999 / hard ≥0.98 / precision_core ≥0.995、边界 0bp 偏移 ≥97%；多 motif 区域不再被 normalize 静默跳过；生产默认 gated 接入后 eval742/all920 不低于 PRD-01/现有基线，无正常位点回归 |

---

## 1. 背景与问题

- 现有 `prod_v4t_d7` 的残余边界失败（B 类 9/29，见 `failure_analysis/REPORT.md`）与 compound/等位特异问题：
  - 边界相位/partial motif 过延伸（S03 PM20F v33 span 21 vs 31；S09 PM22F 91/92；S04 PM21F 4 vs 6）；邻接 SSR 并入（S09 PM30F l1 左 flank 含 TG repeat 残留）；compound/参考等位切换（S14 PM05F 四 region 坐标互换、S19 PM07F l1 14bp vs 40bp）。
  - v33 1,861 个 region 行中 **297 行（16.0%）含多个 primitive motif class**，涉及 **264/856（30.8%）有区域扩增子**；现有 `normalize.rs` 对 multi-class 直接跳过（`normalize` 只处理单一 cyclic rotation class 且模板纯度≥0.98）。单 motif 扫描会漏掉 compound 入口/出口（S09 PM13F l1 `AAGAx6;CAAx3` 仅解析右半）。
  - 等位基因长度差与 50:50 结构性杂合导致：mode/compressed consensus 翻转（S09 PM10F；S19 PM07F truth 自身两 run region1 分别 12bp/40bp；S14 PM05F 两 run skeleton ed=24）。
  - 低支持 hard/等位特异区域：161 个 hard 中 160 个依赖“支持簇→MSA 投影→等位基因特异 flank”；只用多数/公共边界会系统性丢失（反例 S04 PM14F：mode/skeleton 与 minor CGCT allele 在 repeat/flank 存在 indel，公共 flank 完全匹配失败）。
- 原型验证（`runs/job08_flank_research/msa_changepoint/REPORT.md`）显示：
  - `msa_allele_mode`（mode lane + MSA 投影 + exact-chain canonicalization + 等位基因特异 flank + read 级验证）：truth recall **0.9995**、hard recall **1.0000**、precision_core **0.9979**、25bp flank 全等 **100%**、边界 0bp 偏移 L/R **99.8%/97.6%**（均值 0.01/0.07bp）；长 truth（2120/199）recall 0.9986 / hard 0.9849 / prec_core 0.9986；
  - 修复 v33 29 个不一致位点中的 21/29（`msa_exact_compressed`；v4 25、p2 17、cc 13）；
  - **但端到端一致性下降**：eval742 最佳 691/742（vs v33 707、cc 708、p2 716、v4 726）；主因 truth 边界与生产模板边界口径差异、run-specific hard 如实输出、50:50 结构性杂合 lane 翻转、额外 novel 短重复区域。
  - 纯 HMM 单独不可用（recall 0.62、边界偏移 0.7–1.9bp、precision_conservative 0.45），但 80% 后验 CI 覆盖真值边界约 84%/侧，是有效的**边界不确定性/回退信号**。
  - 多 motif/compound 需要专门区段化：TGTG 等重复边界与 partial motif、交替/复合 motif 的单 motif 打分不适用（model_in_loop 也证实 compound 上单 motif lattice/纯度评分无定义）。

**结论**：本方案在“边界与难位点真值保真”上明显最强，但若直接替换现有 flank 会损害下游基因型一致性。PRD 定位为：**高保真边界/置信度/allele-aware/多 motif 层，先影子与诊断/归一化增强，再按本 run 内部缺陷门控接入难位点，不改变 C 类分型阈值**。

---

## 2. 目标 / 非目标

### 目标
1. 提供与现有 hp_tr_finder/cluster 兼容的 **canonical lane + MSA 投影 + exact-chain canonicalization** 边界发现器，显著提升边界精确率与 hard/compound 召回（truth 指标见 §6）。
2. 支持**多 motif/compound 的 DP/HMM 区段化与归一化**，解除 normalize 对 30.8% 扩增子（multi-class）的静默跳过，统一 region/子 motif 的 canonical 长度语义。
3. 提供 **allele-aware 支持簇与等位基因特异 flank**，在多数 lane 缺失/退化的 hard 位点保留真实等位边界；输出被支持簇的原生 flank 与来源标签。
4. 输出**边界置信度/不确定性（HMM 后验、80% CI、multimodal、source）**，供门控、回退与人工复核；所有阈值/统计严格 run-local/amplicon 独立。
5. 在不破坏现有 schema 与默认行为的前提下，以 shadow/gated 方式接入，确保 e2e 不回归。

### 非目标
- 不改变 `genotype.rs` 的 EM/阈值/网格逻辑（C 类模型问题另立项）；不处理跨 run/跨扩增子共享（禁止用两-run 对称性做运行时筛选）。
- 不新增外部 C/C++/CLI 依赖；纯 Rust 自实现（复用 `rsedlib`、`ssr.rs`）。
- 不把纯 HMM 结果单独作为边界输出（必须 exact-chain/unit canonicalization 收口）。
- 首期不做全量替换默认 `prod_v4t_d7`；不做“模型闭环全网格边界搜索”（model_in_loop 已证明不可辨识/过拟合，仅采纳其 span-phase 思路入 PRD-01/本 PRD 的缺陷门控）。

---

## 3. 方案设计

### 3.1 流水线与模块

```
per amp (run, barcode, primer), isolated:
  reads = Q20 reads; length filter [0.5, 1.5] x median
  (lane selection)  coord_mode ∈ {mode, longest_supported, template_v4}
      build skeleton consensus（加权多数；同长直接列投票）
  (MSA projection)  all unique reads / supported-cluster consensuses
      global NW (edlib CIGAR, = X I D) → skeleton
      profile stats per column: cov, gap, ins, base counts, entropy, lag-k agreement (k=2..6, pure runs)
      gap-compressed coordinate: comp_prefix (fold majority-gap columns into growable blocks)
  (canonical detection on skeleton)
      exact motif-chain (v09 semantics) —— 主检测器，保证完整 motif 单位
      HMM/changepoint (semi-Markov, states N + R_2..R_6) —— 仅置信度/CI + 受限 candidate proposal
      unit-grid trim + compound merge (gap<= merge_gap_exact)
  (allele-aware clusters)
      supported exact-length clusters consensus (count >= max(3, frac*N), frac 0.005, <=24)
      detect on each cluster; project boundaries via CIGAR boundary map + comp_prefix
      group with majority regions by overlap/distance/motif-class primitive root
      read-level validation (12bp anchors ordered, inter span>=min_ssr_len, purity>=0.75,
                            support >= max(3, ceil(1% reads)))
  (boundary canonicalization)
      exact-chain + unit-grid floor; compound token decomposition (multi-class)
      boundary confidence from HMM posterior; multimodal/allele spread flags
  (output)
      flanks.tsv 37 cols compatible (+ sidecar/extended diagnostics)
      flank_source: canonical | cluster_projected | cluster_allele
  (multi-motif normalization)
      extend normalize.rs: multi primitive-class regions -> canonical per-token/region length
```

### 3.2 核心算法要点（来自 `msa_changepoint` 与 `literature_survey`）

1. **坐标 lane**：默认 `mode`（与 truth 口径一致，truth recall 0.9995）；为 e2e/模板对齐提供 `longest_supported` 与 `template_v4`（复用现有 `choose_ref_cluster` 的 v4 模板长度规则）选项。gap-compressed 坐标只用于投影/统计/置信度，**不作为唯一输出 consensus**（50:50 结构性杂合下 compressed consensus 两 run 可能差 16 edits，如 S09 PM10F）。
2. **MSA profile 与 pure-run lag-k**：
   - 只统计“连续非 gap 且列间无 insertion”的 pure-run 上的 lag-k 一致对，按 unique 序列计数加权；避免 aligner gap 摆放影响相位；
   - 序列级 LLR：`p_R` 默认 0.92–0.95（推荐 0.95 偏保守），局部背景 `p_N(t)=Σ f_b(t)^2`（±25bp 窗口，`p_N >= p_R-0.02` 时 LLR=0）自动压制 homopolymer/低复杂度；
   - 半马尔可夫分段 DP：状态 `{N, R_2..R_6}`，段 `[a,b)` 长度 ≥ max(min_ssr_len, 3k)，段罚 μ=2.0；复杂度 O(L²·5)，L≤800；只对 canonical lane（或缺失 exact-chain 的簇）跑，避免每簇 HMM 的 O(C·L²K) 开销。
3. **HMM 只作置信度与受限候选**：
   - 输出 `P(R at j)`、边界后验 `P(left=a)/P(right=b)`、±8bp 最短 80% CI、`boundary_conf_l/r`、`boundary_ambiguous`；
   - 不把 HMM 边界直接写入 flanks；仅当无 exact-chain 且 HMM purity ≥0.88、边界 CI 窄、读级验证通过时才作为受限候选（hybrid 模式）；
   - 典型信号：S03 PM20F terminal partial GTTG → `R_post=0.028` CI 128–132；S09 PM22F CT/CCCT 过延伸 `R_post=0.004`；低置信可直接回退模板/seed。
4. **exact-chain canonicalization（最终边界收口）**：
   - 复用 `ssr.rs::find_ssr_hits_v09` 语义（unit 2–6、≥3 连续同 motif 拷贝、primitive motif、rotation/nested dedup、hit merge gap 12、locus merge gap 12）；
   - 右端 floor 到完整 motif 单位（trim_to_unit=true），剔除 partial motif 末端（S03 PM20F、S01 PM01F）；compound region 用有序 primitive motif token 集合并合并（gap≤merge_gap_exact）。
5. **allele-aware 支持簇与等位特异 flank**：
   - 对支持长度簇 consensus（`count ≥ max(3, cluster_min_frac·N)`，默认 frac 0.005，最多 24 簇；sweep 显示 frac 0.005→0.05 hard recall 1.0→0.758，precision_core 稳定 0.9979）运行同一检测器；
   - 用簇 consensus→骨架全局 CIGAR 建立 `q_boundary -> skeleton_boundary` 映射，再经 `comp_prefix` 投到公共坐标；按区间重叠/距离≤12bp + primitive motif class 分组；
   - 与 majority canonical 区域重叠的簇实例仅作为支持证据（边界取 canonical lane）；majority lane 不存在或仅为 insertion 的 hard/等位特异区域，取最高真实 read 支持簇 consensus 的**原生 flank**，标记 `flank_source=cluster_allele/cluster_projected`；
   - 输出 `boundary_allele_spread`（各支持簇边界偏移范围），决定是否保守公共 flank 或等位特异 flank。
6. **多 motif/compound 区段化与归一化**：
   - 输出 region 的 ordered motif tokens / primitive rotation classes（现有 `motif_norms` 字段语义扩展/规范化）；
   - 扩展 `normalize.rs`：对 multi-class 区域按 token 序列（允许 interruption/skip、1bp indel 相位跳转）做 DP/Viterbi 分割与 canonical 长度计算，替代当前直接跳过；输出 region canonical span 语义保持 `region_summary` 与现有单测一致（floor/trim 规则需锁定 golden）；
   - 单 class 纯 repeat 保留现有 exact-run 快路径，多 class/低纯度/边界异常时才走 DP/HMM，控制性能。
7. **与 stage-2 / measurement 协同**：
   - 发现端输出 boundary + motif/unit + per-read growable-block tract 长度直方图；测量端继续用 anchor + normalize；
   - 修正 v33 `refined` 行禁用 normalize 的问题（PRD-01 已含）；多 motif 区域优先由边界层提供可靠起始/motif 信息。
8. **门控接入策略（避免 e2e 回归）**：
   - **Stage A（影子模式）**：并行计算本方案结果，全部写入 sidecar diagnostics（`msa_regions.tsv` / diagnostics JSONL）；主 flanks.tsv/calls.tsv 不变。用于积累统计与阈值标定。
   - **Stage B（多 motif 归一化增强）**：先把 multi-class 归一化接入测量层（不改 region 集合；风险低、覆盖面 30.8% 扩增子），验证 e2e 不降。
   - **Stage C（受限 gated 采纳）**：仅对满足本 run 内部缺陷条件的候选采用本方案边界/flank：`span % unit != 0`、模板纯度低、边界 HMM 置信度低/多峰、compound/multi-class、hard/allele-specific 簇；且要求该候选在 read 级验证中支持充分、exact-chain 完整。其余位点保持现有模板 lane/seed flanks，以维持下游校准与跨 run 稳定。
   - 明确依赖：run-specific hard 区域导致的 compound 求和差异（S01 PM07F、S01 PM33F、S06 PM32F 等）与近 50:50 hom/het 模型问题（C 类）无法只靠 flank 层解决；应记录为下游 genotyper / region-presence 的后续需求，不在本 PRD 内承诺 e2e 全面超越 v4 基线。

---

## 4. 参数默认值

| 参数 | 默认/推荐 | 说明 |
|---|---|---|
| `coord_mode` | `mode`（truth 优先）；`template_v4` 或 `longest_supported` 供 e2e/模板对齐 | mode truth recall 0.9995/hard 1.0 |
| `cluster_min_frac / abs / max` | 0.005 / 3 / 24 | hard 召回优先；低深度可 0.01 |
| `min_ssr_len / hit_merge_gap / locus_merge_gap` | 6 / 12 / 12（长 SSR 定义 12 / 8 可配） | 与生产/truth 对齐 |
| `trim_to_unit` | true | 右端 floor 完整 motif |
| `p_repeat`（HMM） | 0.92–0.95（默认 0.95 保守或 0.90 折中，需定标） | 序列级重复匹配概率 |
| `pn_window` | 25 bp | 局部组成背景窗口 |
| `segment_penalty` μ | 2.0 | HMM 段罚 |
| `hmm_min_purity` | 0.80（hybrid 候选 0.88） | 过滤 partial 伪重复 |
| `max_span` | 300 bp | 长 repeat 上限（可配到实际数据 P99） |
| `read_val_min_frac / abs / purity / anchor_len` | 0.01 / 3 / 0.75 / 12 | 新增 allele 区域读级验证 |
| `boundary_conf_low` | 0.2 或 CI 宽度 >2bp 标记 `boundary_ambiguous` | 仅标记/回退，不做存在门控（与 PRD-01 结论一致） |
| `qual_weight` | false（Q20 CCS） | 低质量数据可开；逐碱基 `sqrt(q_w(j)q_w(k))` |
| `length_filter` | 0.5–1.5×median | 排除 dimer/off-target |
| `allele_flank_policy` | `cluster_allele` 仅用于 majority 缺失区域；其余输出 canonical | 保持一行/region 37 列兼容 |

CLI/配置建议：
- `--flank-boundary-layer {off, shadow, gated}`（默认 `off`，经 A/B 验收后开关）
- `--boundary-layer-coord-mode {mode,longest_supported,template_v4}`
- `--multi-motif-normalize {off,on}`（Stage B 独立开关）
- `--boundary-diagnostics <path>` 输出扩展字段：`boundary_conf_l/r`、`boundary_ci_l/r`、`boundary_allele_spread`、`boundary_ambiguous`、`flank_source`、`boundary_source_purity`、`hmm_segment_purity`、`motif_decomposition`。

---

## 5. 纯 Rust 实现设计

| 模块 | 职责 | 关键接口/结构 |
|---|---|---|
| `src/msa_profile.rs`（新增） | unique/簇代表过滤、骨架选择、全局 NW/CIGAR、profile 列统计、gap-compressed map | `Profile { L, canon: Vec<u8>, comp_prefix: Vec<u32>, kept: Vec<bool>, col_stats }`、`build_profile(seqs, coord_mode) -> Profile`、pure-run lag-k；复用 `rsedlib::edlib_align(Global/Path/Extended)` 与现有 `global_path_cigar` |
| `src/changepoint.rs`（新增） | 序列级 LLR、半马尔可夫 MAP DP、可选 Forward-Backward CI | `hmm_segment(profile, cfg) -> SegmentResult { regions, boundary_post, ci }`；`llr[k][t]` 前缀和/DP O(L²K)，后验流式/限 `max_span` |
| `src/motif.rs`（新增/重构） | primitive root/rotations、motif purity、exact-chain、unit-grid trim、compound 合并/分解 | 复用/移植 `ssr.rs::find_ssr_hits_v09` 并保持黄金 fixture 对齐；`best_motif`、`trim_to_unit`、`split_compound` |
| `src/allele.rs`（新增） | 支持长度簇 consensus、CIGAR boundary map、投影分组、读级验证 | `align_boundary_map(q, skel) -> Vec<u32>`、`group_projected_regions`、`read_anchor_support` |
| `src/flank.rs`（修改） | 新 `FlankMode::MsaBoundary` 或 shadow/gated hook；兼容 FlankRow 37 列 + sidecar 扩展 | `discover_msa_boundary(...) -> (LocusMeasurement, Vec<FlankRow>, Diagnostics)`；不改默认行为除非开关开启 |
| `src/normalize.rs`（修改） | 多 motif/compound canonical 长度归一化；与单 motif 快路径共存 | `NormalizeConfig` 扩展 `allow_multi_motif`；`find_canonical_tract_multi`；保留现有 API/测试 |
| `src/cli.rs` / `src/pipeline.rs`（修改） | 配置解析、shadow/gated 路由、sidecar 输出；每 amp 独立并行 | 无跨 amp/run 状态 |

复杂度/性能估算（来自原型与设计）：
- 原型 Python：单扩增子 exact majority ~0.08s，allele-aware 含簇检测+读验证 ~0.19s；2 run 1,756 amp、64 进程 wall ~6.5s。
- Rust 预估：unique reads 对齐（U≈50–150 × L≈300–800）<1–2ms/amp；exact-chain <1ms；HMM O(L²K) 仅 canonical lane（+低置信簇）~5–15ms/amp；2 run 40 workers wall ~1–3s（后验全开略增）；每线程 workspace O(UL) 路径 + 可选 O(L²K)（max_span=300 时 <10MB）；固定排序/平局规则保证确定性。

---

## 6. 验证与验收计划

### 6.1 单元/黄金测试
- `align_boundary_map`（含 I/D 边界）、pure-run lag 统计、DP vs 短序列暴力最优、forward-backward 概率归一/CI 校准；
- primitive/rotation/exact-chain/multi-motif 分解与 `ssr.rs`/`normalize.rs` 现有 fixtures 完全对齐（含 `tests/fixtures/ssr_cases.json`、`measure_cases.json` 等）；
- 案例 golden：S03 PM20F（terminal partial GTTG）、S09 PM22F（compound CT/CCCT）、S04 PM21F、S04 PM14F（allele-specific flank）、S01 PM33F r1 ACAGC、S13 PM34F ATGTGG、S19 PM07F（两 run 结构性差异）、S09 PM13F l1（AAGAx6;CAAx3）、S09 PM10F（50:50 compressed 嵌合风险）。

### 6.2 Truth 与边界指标（影子模式优先）
- 数据：v33 amplicut FASTQ 两 run 独立；truth `truth_prod_v2_inner`（3759/161）与长 truth（2120/199，min12/gap8）。
- 目标（shadow, mode lane allele-aware）：recall ≥0.995（实测 0.9995）、hard ≥0.98（实测 1.0）、precision_core ≥0.995（0.9979）、边界 0bp ≥95%（实测 L 99.8%/R 97.6%）、25bp flank 全等率 ≥95%（实测 100%）、CI 覆盖 ≥80%；
- 分来源统计 FP/novel（`exact_chain`、`cluster_projected`、`cluster_allele`）与多 motif/长 SSR 子集。

### 6.3 多 motif 归一化（Stage B）
- 指标：297/1861 multi-class 行中可成功归一化比例（目标 >95%）；与现有 `counts_raw/adj`、单 motif 快路径一致性；受影响位点（S09 PM13F、S09 PM33F、S19 PM07F、S15 PM39F 等）两 run length/het-hom 不降；默认关闭时与现有输出 field-for-field 一致。

### 6.4 端到端一致性（Stage C 门控）
- 先报告影子模式全量对照：eval742/all920 与 v4 (726/742,/843)、v33 (707/742,/822)、cc (708,/826)、p2 (716,/831)、本方案 ungated (682–691)；
- gated 准入门槛：eval742 length consistency ≥ PRD-01 后基线，且新增不一致位点数 < 修复数（净正收益或至少 0 净回归），compound/hard/single 分层无回归；het/hom 不降；
- 若门控后仍无法达到 e2e 门槛：保持 shadow 模式交付诊断/多 motif 归一化，不做默认切换；同时输出给下游的 region presence / genotyper 需求说明（run-specific hard 区域、近 50:50 等位、`auto_grid` 相位等）。

### 6.5 隔离/性能/回归
- 单扩增子沙箱输出与全量逐字段一致；无跨 amp/run 状态；线程数无关的 bitwise 稳定输出；
- 两 run 全量 wall ≤2× 现有 flank discovery 或 40 worker <5s；峰值内存增量 <100MB/worker；
- `cargo test`、`cargo clippy --all-targets -- -D warnings`、`cargo fmt --check`；原有 `mode`/`prod_v4t_d7` 输出在开关关闭时不变。
- 阈值标定：在开发位点（非 eval742）定标，再报 eval742/all920；禁止用跨 run 一致性做运行时选择；split-half/bootstrap 检查候选稳定性。

---

## 7. 风险与失败场景

1. **e2e 一致性回归（高）**：truth 指标强但 ungated e2e 682–691；根因见 §1。缓解：shadow 先行、模板 lane 选项、缺陷门控、不改变 C 类模型、与下游协同后再扩大采纳。
2. **lane 翻转与 50:50 结构性杂合（高）**：mode/compressed 多数表决跨 run 不稳定（S09 PM10F、S19 PM07F、S14 PM05F、S17 PM15F）。缓解：压缩坐标仅作投影/统计；输出 allele spread/多峰标记；优先 `mode`/`template_v4`，低深度或高结构杂合回退现有模板。
3. **HMM 过延伸/相位偏差（中）**：partial motif、低复杂度 flank 过延伸；必须 exact-chain + unit-grid trim 收口；低置信仅作信号，不直接输出边界。
4. **多 motif 语义与 genotype 兼容（中）**：compound 区域拆分/合并阈值（merge_gap 12 vs 8）、canonical 总长度定义需与 `region_summary`/phased sum 对齐；单测锁定 floor/trim 规则；必要时只对测量端归一化、不改 region 数量。
5. **低支持 hard 与 novel 短重复（中）**：cluster_min_frac 0.005 会引入 ~98 个 novel/short repeat（如 PM25F CAG×3、PM39F CCAG×3）并可能扰动 e2e；需依赖读级验证、缺陷门控与后续 region presence 判定；阈值 sweep 已有数据（hard 1.0→0.758 by frac 0.005→0.05）。
6. **allele-specific flank 的 anchor 支持波动（中）**：等位特异 flank 在其它等位 reads 中支持低，可能引入 run 间差异；输出 `anchor_frac/flank_conservation`，低保守时回退公共 canonical flank 或模板 flank；只在多数 lane 缺失区域使用等位特异 flank。
7. **性能/内存**：每簇跑 HMM 成本高；限制 HMM 只跑 canonical lane / 低置信簇，限制 max_span，缓存 unique reads CIGAR；高深度扩增子设上限/下采样保护（不跨扩增子）。
8. **真值定义偏差**：`truth_prod_v2_inner` 仍是 mode 边界体系，0.9995 部分反映同口径；需同时报告长 truth、边界偏移诊断与人工复核案例，不把 truth 指标等同于生物学真值。

---

## 8. 工作量与实施阶段

| 阶段 | 内容 | 人日 |
|---|---|---:|
| S1 | `msa_profile` + `motif`（exact-chain/unit trim/compound 分解）+ 黄金测试 | 2–3 |
| S2 | `changepoint` HMM + 后验/CI + 置信度校准 | 2–3 |
| S3 | `allele`（支持簇、CIGAR 边界投影、等位特异 flank、读级验证） | 2–3 |
| S4 | `flank.rs` shadow/gated 集成 + diagnostics + CLI + 兼容回归 | 1.5–2.5 |
| S5 | `normalize.rs` 多 motif 归一化 + 单测/golden | 2–3 |
| S6 | 两 run 全量验证、消融、门控标定、性能与隔离审计、文档 | 2–3 |
| 合计 | | **10–15**（不含下游 genotyper 改造；若需与 region presence/分型联合建模另加 2–4 周研究） |

---

## 9. 参考与证据路径

- MSA/变点原型与结果：`runs/job08_flank_research/msa_changepoint/REPORT.md`（`results/metrics_summary.tsv`、`results/cand_mode_aa_both.tsv`、`results/boundary_confidence_cases.tsv`、`results/v33_mismatch_cases.tsv`；脚本 `prototype.py`、`run_prototype.py`）
- 外部 HMM/多 motif/allele-SNV 机制：`runs/job08_flank_research/literature_survey/REPORT.md`
- 复合/边界相位/不可辨识性分析：`runs/job08_flank_research/model_in_loop/REPORT.md`、`runs/job08_flank_research/failure_analysis/REPORT.md`
- 基线：`runs/job08_flank_methods/REPORT.md`、`runs/job08_flank_validation/VALIDATION.md`、`runs/job08_corn_genotyping_v33_prod_v4t_d7_flank_refine_uniform/`
- 代码：`ssr_region_ml_rs/src/flank.rs`、`src/normalize.rs`、`src/measure.rs`、`src/ssr.rs`、`src/genotype.rs`、`src/pipeline.rs`、`src/model.rs`
