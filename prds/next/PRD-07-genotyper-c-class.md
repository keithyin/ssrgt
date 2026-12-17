# PRD-07：下游分型 C 类问题修复（GenotyperCClass v1）

| 项 | 内容 |
|---|---|
| 状态 | 待评审（P1，flank 路线收敛后的主要收益来源） |
| 优先级 | P1 |
| 范围 | `ssrgt/src/genotype.rs`（分型决策与多 region 合并）及相关 diagnostics；不改 flank 发现算法 |
| 依赖 | PRD-05（冻结基准，用于在 `template_ssr` 最佳 profile 上重新归因残余不一致）；PRD-06（确定默认 profile） |
| 预估工作量 | 6–9 人日 |
| 验收目标 | 在固定基准上：残余 length 不一致位点相对基线净减少 ≥3 且无新增回归；het/hom 不一致不增加；近 50:50 双峰、adjacent minor、multi-region phasing 三类均有明确修复与单测；truth/正常位点零回归 |

---

## 1. 背景与问题

- failure_analysis（基于 v33 = 旧 `prod_v4t_d7`/`cluster_consensus` 路线）对 29 个不一致位点归因：**C 类 10/29（34.5%）** 的 flank 在两 run 逐字相同，问题完全在下游分型模型：
  - **C1 minor/zygosity 阈值（6 个）**：S03 PM20F（25 峰 20.8% vs 11.8% → 21/25 vs 21/31）、S09 PM13F、S09 PM33F、S19 PM08F、S20 PM33F、S22 PM30F；
  - **C2 近 50:50 双峰（1 个）**：S17 PM15F（24/26 各约半数，run1 hom26 vs run2 hom24）；
  - **C3 multi-region phasing/allele 选择（3 个）**：S04 PM09F、S19 PM05F、S22 PM12F。
- 现有实现（`src/genotype.rs`）相关参数：
  - `min_minor=0.15`、`adj_minor=0.40`、`adj_minor_longer`（legacy 0.40；`--het-refine true` 时 `0.25`）、`min_minor_reads=10`、`het_mode_margin_per_read=0.10`；
  - `call_region()` 中 hom/het 判定依赖 panel-kernel ML 与 minor 阈值；`merge_regions()` 负责多 region 汇总；`trim_outliers()` 影响长度分布；
  - `modal_guard`、`het_mode_guard`、`adj_minor_longer` 等已缓解部分问题，但 C 类问题在旧基线仍占 1/3。
- **重要校正**：上述 A/B/C 分类是在 v33（`cluster_consensus` 路线）上做的。当前最佳 `template_ssr` + het-refine（v15）在固定 743 口径下仅 10 个 length 不一致、4 个 het/hom 不一致，**必须先在同一基准上重新归因残余 10 个不一致位点**，再决定 C1/C2/C3 中哪些仍存在、权重如何。
- 残余差异分布显示 `template_len` 在 `cluster_consensus` 路线只有 637/724（88%）一致，而 `template_ssr` 为 720/743（96.9%）；说明不同策略下残余位点集合不同，不能沿用旧清单直接改阈值。

## 2. 目标 / 非目标

### 目标
1. 在 PRD-05 冻结基准与 PRD-06 默认 profile 上，重新产出残余不一致位点的逐条归因表（A/B/C 新分类，含序列/直方图证据），明确其中 C 类数量与子类。
2. 针对仍存在的 C 类问题提出并实现 run-local、确定性的分型改进（候选方向，需数据验证）：
   - **近 50:50 双峰判定**：当次峰位于主峰相邻一个 unit 且次峰权重接近 0.5（例如 0.35–0.65）并具有足够 reads 支持时，避免被 hom 模态/EM 边距规则误判为 hom；考虑显式双峰检验（两峰高度、峰宽、间隔）与置信度诊断，输出新诊断字段（不改 calls.tsv 列）。
   - **adjacent minor 阈值一致性**：对 unit=2 与 unit>2、minor 更长/更短统一语义，核查 `adj_minor=0.40` / `adj_minor_longer=0.25` 与 `min_minor=0.15` 的交叉场景；用固定基准 + truth 做小网格验证（只在 dev 集选择，按 PRD-05 协议）。
   - **multi-region compound/phasing**：在 `merge_regions()` 中明确 weak/hard 行不得单独驱动 compound 求和或 `n_regions` 变化（runtime 只使用 run-local 自身诊断）；对近 50:50 个 region 的 allele 选择引入确定性 tie-break 与诊断，不依赖跨 run。
   - **低支持/弱峰过滤**：例如 `trim_outliers`/stutter 模型导致的次峰权重偏移，核查是否把真实 50:50 峰压成 <0.15。
3. 新增调用级诊断字段（sidecar JSONL 或扩展列，schema 向 PRD-09 对齐）：`minor_frac`、`minor_reads`、`primary_frac`、`near_half_flag`、`adj_minor_req`、`merge_reason`、`region_phasing` 等，用于后续排查与验收分层。
4. 所有修改必须通过既有 golden/单测与固定基准，默认关闭或通过 profile 开关控制，保持 `calls.tsv` 10 列 schema 不变。

### 非目标
- 不改 flank 发现/边界算法（A/B 类问题归 PRD-06/08/11）；
- 不用跨 run 一致性/对称性做运行时决策或调参目标；
- 不重写 EM/panel 内核（除非有证据表明是根因，需单独评审）；
- 不追求把 truth recall 作为唯一标准（truth 为 region 级，分型一致性仍需联合看）。

## 3. 方案设计

### 3.1 步骤 0：残余失败再归因（必须先做）

在固定基准上用当前最优 profile 生成两 run 输出后，对残余不一致位点逐条生成：
- calls.tsv 两 run genotype/zygosity/region_summary 对比；
- diagnostics JSONL 的 `raw_len_counts`、`counts_adj`、`counts_ext` 直方图；
- per-read 长度快照（离线脚本读取 FASTQ 或复用 diagnostic 直方图）；
- 与 truth 区域边界交叉验证，判断是真分型差异还是上下界口径差异。

产出 `runs/<eval>/c_class_reanalysis.tsv` 与更新后的分类报告。

### 3.2 分型逻辑改进点（按再归因结果选取）

1. **near-50:50（C2）**：
   - 在 `call_region()` 的 hom 分支之后、最终输出之前增加双峰检测：将 `counts` 排序，若 top2 峰间隔 = 1 unit 且两者权重均在 [w_lo, w_hi]（默认 0.30–0.70，可配），且峰宽/ reads 支持满足条件，则标记 `near_half_flag=true` 并按 het 输出（或保留 hom 但输出诊断，由评审决定；优先方案：按 het 输出，测试真值一致性）；
   - 与 `het_mode_guard` 的交互需明确：不得把真实 hom 的低 stutter 次峰（<0.15）误升为 het；
   - 单测覆盖：50:50、60:40、90:10、stutter-only、低 reads、相邻非整 unit 偏移等边界案例。
2. **adjacent minor（C1）**：
   - 明确 `adj_minor` 当前在 `call_region()` 的应用路径（`minor_req = max(min_minor, adj_req)`），检查 `min_minor_reads` 与 `--het-refine true` 的 `adj_minor_longer` 组合在固定基准上的 fixed/broke 列表；
   - 仅在 dev 集做小范围阈值网格（≤10 组），在 held-out 报告一次；若无法净收益则保持现状并记录结论；
   - 为 C1 位点输出 `adj_minor_req` 与 `minor_reads` 诊断。
3. **multi-region phasing/compound（C3）**：
   - 检查 `merge_regions()` 中多 region 等位组合如何合并、`phase_support` 如何计算；
   - 明确 `weak/hard/ref0` 行是否可能单独驱动 compound：若会，则降级（不参与求和/不改变 `n_regions`）并记诊断；
   - 对近 50:50 的结构性杂合/compound region，定义确定性的 allele selection 规则（依据 region 内 support/长度一致性等 run-local 统计），输出 `region_phasing` 诊断，避免 run 间模式翻转；
   - 单测覆盖多 region 合并、phase_support、weak/hard 降级。

### 3.3 诊断与可观测性

- 扩展 `--diagnostics` JSONL 的 per-locus 字段（新字段向后兼容，阅读方忽略未知字段）；
- 具体阈值/决策路径写进 `README.md` 的 genotyping 章节，并配单测锚定。

## 4. 参数默认值

| 参数 | 默认 | 说明 |
|---|---|---|
| `min_minor` | 0.15（现状） | C1 阈值，不在未验证前更改 |
| `adj_minor` / `adj_minor_longer` | 0.40 / 0.25（`--het-refine true`） | 现状 |
| `min_minor_reads` | 10 | 低 reads 保护 |
| `near_half_w_lo/hi` | 0.30 / 0.70 | 新双峰检测，opt-in 或经 profile 验证后启用 |
| `weak_hard_no_compound` | true | 新规则（对齐 PRD-01 硬约束） |

## 5. 纯 Rust 实现设计

- 改动集中在 `src/genotype.rs`（`call_region`、`merge_regions`、`GenotypeOpts`、`write_calls_tsv` 的诊断旁路），必要时 `src/measure.rs` 的 region 计数输入（仅读，不改算法）；
- 不引入新 crate；保持数据流 per-locus 独立；
- `calls.tsv` schema 不变：如果新增与分型有关的诊断，写到 `--diagnostics` JSONL 或可选 `calls_diagnostics_<run>.tsv` sidecar；
- 新规则通过 `GenotypeOpts` / CLI flag 控制，默认行为必须经评审确认是否启用（建议验证通过后随 PRD-06 profile 启用）。

## 6. 验证与验收计划

### 6.1 单元/黄金测试
- 覆盖 near-50:50、adjacent minor、merge/phasing、weak/hard 降级、no_call/低 reads 边界；
- 现有 `ssrgt/src/genotype.rs` 内联测试全部通过；`cargo test` 全绿。

### 6.2 固定基准指标
- 在 PRD-05 基准（fixed 743 + all920）与 PRD-06 推荐 profile 上：
  - 残余 C 类不一致位点减少 ≥50%（相对重新归因结果），总体 length 不一致净减少 ≥3；
  - het/hom 不一致 ≤ 基线；
  - fixed/broke 明细：`broke = 0` 或对每例有明确解释；无正常（A/B 类已一致）位点回归；
  - truth：recall / hard recall / precision_core 不下降；正常位点分层不回归；
  - 两 run 全量运行时与内存不显著变化（<1.1×）。

### 6.3 隔离与确定性
- 单扩增子沙箱与全量输出一致；线程数无关稳定；
- 相同输入两次运行输出字节一致。

## 7. 风险与失败场景

1. **旧 C 类清单不适用当前路线**：v15 仅 10 个 length 不一致（且含少量 A/B）；不做再归因可能导致修错对象。缓解：§3.1 为硬前置。
2. **阈值微调过拟合**：743 位点样本小，任何单阈值都可能在其他数据（all920/新 run）失效。缓解：dev/held-out 协议，固定基准外另报 all920，规则尽量基于结构性统计而非单一常数。
3. **把真实 hom 误判为 het**：near-50:50 规则对 stutter 峰敏感，可能破坏大量正常 hom。必须用全量 hom 位点做回归，要求 normal regression = 0。
4. **compound/weak-hard 规则改变 `n_regions` 语义**：下游报告/汇总依赖 `region_summary`，需与 PRD-09 诊断一起验证并保持 37 列 schema 兼容。
5. **truth 口径偏差**：truth 为 region 长度/边界级，不直接给分型；不可仅凭 truth 判断 C 类修复成功，应联合两 run 一致性 + 人工抽查案例。

## 8. 工作量与实施阶段

| 阶段 | 内容 | 人日 |
|---|---|---:|
| S1 | 固定基准残余失败再归因（脚本 + 案例表 + 分类报告） | 1–1.5 |
| S2 | near-50:50 双峰检测 + 诊断 + 单测 | 1.5–2 |
| S3 | adjacent minor 网格验证 + 确定性 tie-break/phasing + weak/hard 降级 | 1.5–2.5 |
| S4 | 固定基准/truth/正常位点回归、性能/隔离审计、文档 | 1.5–2 |
| 合计 | | **6–9** |

## 9. 参考与证据路径

- 失败分类：`runs/job08_flank_research/failure_analysis/REPORT.md`、`v33_mismatch_classification.tsv`、`v33_mismatch_detail.txt`、`v33_raw_analysis.txt`
- 分型源码：`ssrgt/src/genotype.rs`（`GenotypeOpts`、`call_region`、`merge_regions`、`genotype_locus`）
- 现有相关缓解：`ssrgt/README.md` 中 hom-region modal guard、het-pair refinements（`het_mode_guard`、`adj_minor_longer`）
- 固定基准与指标：`prds/next/PRD-05-frozen-evaluation-benchmark.md`
