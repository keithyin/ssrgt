# PRD-04：TR-slice 单倍型聚类、POA/迭代 Consensus 与 Flank-SNV 分相（TRSliceCluster v1）

| 项 | 内容 |
|---|---|
| 状态 | 待评审（Phase 3 / 长期可选；仅在 PRD-01/02/03 后仍存在同长单倍型/嵌合 consensus 问题且资源允许时立项） |
| 优先级 | P2（可选增量，不建议全量替换） |
| 范围 | `prod_v4t_d7` 之后/替选的读段组织与 consensus 层：按 TR/repeat slice 聚类、同长多单倍型拆分、POA/迭代 consensus、flank-SNV 分相 |
| 依赖 | PRD-01（locator/valid_frac）；与 PRD-02（边界/多 motif/等位特异）、PRD-03（catalog）互补 |
| 预估工作量 | 7–12 人日（核心实现与验证；含纯 Rust 轻量 POA/affine consensus 与性能回退） |
| 验收目标 | 在 gated 的“同长多单倍型/compound-hard”子集上恢复被基线丢失的 hard 区域（原型恢复 S14 PM05F、S15 PM13F 等 8 个基线漏检）且无正常位点回归；全量 e2e 不低于基线；性能满足约束 |

---

## 1. 背景与问题

- 现有 `prod_v4t_d7` 按 **exact read length** 聚类，再对簇内 reads 做逐列多数 consensus。该假设在同长度不同单倍型与 compound 上失效：
  - **同长度不同单倍型混合**：compound 位点多个 SSR 长度变化互相补偿（总长相同）时，exact-length 聚类把不同单倍型放同一 cluster，逐列 consensus 形成嵌合体（边界退化/假重复/漏检 hard）。图法原型发现 **744 个扩增子** 存在同长度多 haplotype cluster。
  - **等长等位/相位歧义**：两等位只差 flank SNV/结构、总长接近时，按长度无法分组（如 S19 PM07F 高支持两等位 369/370bp；S04 PM14F minor CGCT allele 与 mode 在 repeat/flank 有 indel）。
  - **consensus 质量**：逐列多数对 indel/嵌合/错误混合敏感；迭代 polishing/图共识可提升边界与序列质量。
- 图/POA 原型（`runs/job08_flank_research/graph_poa/REPORT.md`）：
  - 参考锚定 backbone DAG + bubble/allele 路径 + graph haplotype grouping + 复用 v09/Phase B 完整实现；全量 1,756 扩增子、611,863 reads、80 workers Python 2.8s（Phase A CPU 65s；全量 reads 仅 **76,268 条唯一序列（12.5%）**，可去重降 8×）。
  - 结果总体与 d7 持平：truth_prod（3759/161）基线 recall 0.9785/hard 0.9876/prec_core 0.9959；graph 默认 0.9779/0.9752/0.9957；`locus_merge_gap=4` 时 recall 0.9800/hard 0.9814（多恢复 8 个基线漏检区域：S14 PM05F、S15 PM13F、S16/17 PM39F、S19 PM05F、S21 PM33F 等），但 e2e eval742 704–706 vs 基线 708/742，Jaccard 略降。
  - 增量来自“同长多单倍型分解 + clean haplotype consensus”；代价是全 read 对齐、cluster 数膨胀（10,287 vs 4,094）、阈值/merge gap 敏感、部分 truth 口径/嵌合问题（S18 PM08F 拆分后反而丢失）。
- 外部机制（`literature_survey/REPORT.md`）：TRGT 的 TR-slice 编辑距离聚类 + Ward + central read backbone + repair_consensus；longTR/abPOA/racon 的 haplotype consensus polishing；TRGT genotype_flank/Layer A 的 flank-SNV 分相（minor frac≥0.25、depth≥40、minor reads≥12）。

---

## 2. 目标 / 非目标

### 目标
1. 以 **TR/repeat slice**（经 PRD-01 locator 定位后的 repeat±flank 缓冲区，而非整 read 精确长度）为对象做等位聚类，拆分同长度多单倍型，抑制 stutter/错误/低支持伪簇（最小簇 max(2, ceil(1%N)) + outlier 分配）。
2. 用轻量 **POA 或 affine 加权列/插入桶共识 + 1–2 轮迭代 polish** 生成更干净 consensus，减少嵌合与边界退化。
3. 在等位长度接近/边界歧义时，引入 **flank/padded 区高置信杂合 SNV 分相**，按单倍型拆分 reads/重建 consensus/flanks，解决等长等位与相位翻转。
4. 保持严格 run/amplicon 独立、纯 Rust（不调用 C++ POA 库）、与现有 flanks.tsv/calls.tsv 兼容；按 gated 增量方式接入，保留现有长度聚类快路径与回退。

### 非目标
- 不试图仅靠本 PRD 解决复合区域的单 motif 区段化/归一化（PRD-02）或 primer 端 catalog 测量（PRD-03）；可组合。
- 不改变 genotype/EM 决策模型；不引入外部比对/组装工具。
- 不直接替换默认发现策略；不以跨 run 信息做筛选或优化目标。

---

## 3. 方案设计

### 3.1 流水线

```
per amp (run, barcode, primer), isolated:
  reads = load()
  1. flank 定位 & slice 提取（复用 PRD-01 locator）:
     locate_pair（精确 + fallback，min_flank_id_frac/顺序/偏移门控）
     过滤非 spanning / 截断 / 极低质；可选 max_depth 下采样保护（保低频最小 reads）
     对每个候选/初始 region 提取 TR/window slice = repeat ± flank 缓冲（防 flank SNP 干扰聚类）
  2. slice 去重 & 距离:
     精确去重记 multiplicity（unique 比例可通过 reads 12.5% 量级预估）
     长度差/unit 剪枝；pairwise banded edit distance（rsedlib/自实现 Myers/banded NW）
  3. 聚类:
     层次聚类（Ward/UPGMA），按最小簇 max(2, ceil(0.01*N)) 切树
     约束避免合并相差 1 repeat unit 的真实等位；outlier 分配到最近 consensus
     低深度/单倍体/纯合 -> 单组回退
  4. consensus:
     每簇取 central read（最小总距离/中位长度）作 backbone
     POA（纯 Rust 轻量 DAG）或 affine 对齐 + 加权列多数 + insertion 桶共识
     multiplicity/质量加权；1–2 轮重对齐 + polish 至稳定；输出 purity/一致率
  5. flank-SNV 分相（条件触发）:
     两等位长度差 <=10bp 或聚类边界模糊，且 flank/padded 区存在高置信杂合 SNV
     (minor frac >=0.25, depth >=40, minor reads >=12；低深度放宽需另标定)
     按 flank 单倍型 profile 拆 reads -> 重跑 3–4 得 phase-aware consensus/flanks
  6. SSR 发现与边界:
     对各簇 consensus 跑 v09 finder（+ PRD-02 多 motif/边界组件可选）
     映射回 region/flank；复用 d7 Phase B 合并/验证逻辑
  7. 输出:
     flanks.tsv 37 列兼容（一行/region 代表 flanks）；calls.tsv 语义不变
     sidecar: haplotype clusters/membership、slice distances、consensus purity、
               phase profiles、同长多单倍型标记
```

### 3.2 方案要点与取舍

- **slice 而非整 read 长度聚类**：只把 repeat+缓冲切片用于距离/聚类，避免 flank 侧 SNP/indel/长度噪声干扰；同时保留 exact-length 子簇或 fallback 以恢复 bubble 外 1bp indel 等 hard 等位。
- **去重与复杂度**：全量 reads 唯一序列仅约 12.5%，原型 611k 次全局 NW 对齐在 Rust 中需：
  - unique 精确去重 + multiplicity 加权；
  - banded/bit-parallel 对齐（限制长度差/band 或 WFA 风格）；
  - pairwise slice 距离用长度差/unit 剪枝 + U 上界/下采样保护；
  - 高深度扩增子上限（如 max_depth 250–500，参考 TRGT），保留最低最小簇支持。
- **轻量 POA**：MVP 优先“affine 对齐 + 加权列多数 + insertion 桶 + 1 轮 polish”，自实现复杂度可控；若不足再升级为小型 POA DAG（heaviest bundle/最大一致路径）。必须提供 golden fixtures 校验（含长重复、嵌合、indel）。
- **flank-SNV 分相**：只在高置信位点触发，不做全量 phasing；输出每个 phase 的支持数/比例；低深度或无 SNV 时回退长度/聚类分组，避免噪声拆簇。复用 `primer_cluster.rs` 中 profile/SNV 分析思路（不共享跨扩增子状态）。
- **gated 增量接入**：
  - 默认先作为 shadow diagnostics 输出；
  - 仅在“同长度多 haplotype cluster（高支持 ≥2 簇）或 compound-hard 缺陷”时采用图/TR-slice 聚类 consensus，其余保持现有长度聚类结果；
  - 原型显示 `locus_merge_gap` 敏感（12 vs 4 改变 recall/e2e）：gated 模式下保留原 merge gap 或做双候选比较；不得引入 run-specific 候选扰动 compound 求和（需配合 PRD-01 valid_frac 门控）。
- **与其它 PRD 的关系**：
  - PRD-01 提供 locator/valid_frac，避免非 spanning/弱簇进入 slice 聚类；
  - PRD-02 提供边界 canonicalization/多 motif 分解/边界置信度，可作为本 PRD 的边界后端；
  - PRD-03 的 allele catalog 可作为聚类初始目录/成员去噪参考，但本 PRD 不依赖 catalog。

---

## 4. 参数默认值

| 参数 | 默认 | 说明 |
|---|---:|---|
| `slice_flank_buffer` | 10–25 bp | repeat 两侧缓冲，避免 flank SNP 进入聚类 |
| `min_cluster_reads / frac` | max(2, ceil(0.01*N)) | 参考 TRGT；低深度用绝对/比例自适应 |
| `cluster_method / cut` | Ward/UPGMA + 距离阈值 | 需 golden 调参；避免跨 1 unit 合并 |
| `distance_band / max_edit_frac` | 视 slice 长度；band 限幅 | 纯 Rust banded/Myers，超限丢弃/回退 |
| `max_depth` | 250–500（可配 0=不限） | 高深度下采样保护；保留最小簇 reads |
| `polish_rounds` | 1–2 | 加权列/插入桶；2 轮验证稳定性 |
| `poa_mode` | false（先 affine+column/polish），true 可选 POA | MVP 轻量路径 |
| `snp_minor_frac / depth / reads` | 0.25 / 40 / 12 | flank-SNV 分相触发（按本项目校准） |
| `min_template_diff_for_phase` | ≤10 bp | 等长/近等长等位触发分相 |
| `merge_gap` | 沿用 d7=12（gated 可对比 4/8） | compound 合并敏感项，不跨 run 调 |
| `length_band` | 0.5–1.5×mode | 排除二聚体/off-target |
| `read_val` | 沿用 PRD-01/生产规则 | 12bp anchor、purity≥0.75、最小支持 |

CLI/配置建议：
- `--flank-discovery prod_trslice_v1`（新枚举/开关；默认仍 `prod_v4t_d7`）
- `--trslice-cluster-mode {off,shadow,gated}`（先 shadow）
- `--trslice-poa <bool>`（默认 false，实验开启）
- `--trslice-flank-phasing <bool>`（默认 false/条件触发）
- `--trslice-diagnostics <path>`（cluster、distance、membership、purity、phase profile）

---

## 5. 纯 Rust 实现设计

| 模块 | 职责 | 关键结构/接口 |
|---|---|---|
| `src/tr_cluster.rs`（新增） | slice 提取/去重、pairwise banded edit distance、层次/Ward 聚类、最小簇与 outlier 分配 | `SliceCluster { rep, members, distances, support }`, `cluster_slices(slices, cfg) -> Vec<SliceCluster>`；长度差/unit 剪枝 |
| `src/poa_consensus.rs`（新增） | central read backbone、affine 加权列/插入桶共识、迭代 polish；（可选）轻量 POA DAG | `consensus_polish(reads, weights, rounds) -> (Consensus, purity)`；纯 Rust，不依赖 C++ |
| `src/haplotype.rs`（新增或复用 `primer_cluster.rs` 的 profile 工具） | flank/padded 区杂合 SNV 检测、phase profile 分组、group 支持统计 | `call_flank_snvs(seqs, cfg) -> Vec<Snp>`, `phase_split(reads, snps) -> PhaseGroups`；仅单扩增子内 |
| `src/flank.rs`（修改） | 新策略入口；在 cluster_reads_exact 前/替代接入；gated/shadow 逻辑；FlankRow 兼容 | `discover_prod_trslice_v1(...)`；保留旧路径为 fallback；原 `prod_v4t_d7` 不变 |
| `src/cli.rs` / `src/pipeline.rs`（修改） | 新枚举/参数/诊断输出 | 默认关闭；输出目录 `--force` 语义沿用 |

复杂度/内存：
- slice 去重后 U 条 unique slice：pairwise O(U²·L·band)（长度差剪枝）；N=300 典型 U=50–150 可接受；高深度下采样/预聚类（长度桶/k-mer sketch）保护；
- 层次聚类 O(U² log U) 或小 U 可 O(U³)；共识 O(N·L·avg_indel) 线性；rayon 按扩增子并行；
- 预计单扩增子毫秒–百毫秒级（需 Rust 基准验证）；每线程内存 O(U² + N·L)，设 U 上限/分块回退。

---

## 6. 验证与验收计划

### 6.1 单元/黄金测试
- slice 提取/去重、banded edit distance 与 edlib 对照、聚类阈值与最小簇、outlier 分配、consensus polish 稳定性（打乱输入顺序结果一致）；
- flank-SNV 分相在合成/真实案例（S19 PM07F、S04 PM14F、S19 PM05F、S22 PM12F 等）；
- 黄金位点：S14 PM05F（同长 292bp 拆 132/124 单倍型恢复 AGCx4）、S15 PM13F（206bp cluster 干净 consensus 修复 poly-A flank anchor support=0）、S19 PM07F（369/370bp 等位 + flank SNV）、S18 PM08F（拆分后丢 hard 的反例，需保护/回退）、S09 PM14F、S09 PM30F/S03 PM07F（compound 放大控制）。

### 6.2 指标与验收
- Truth：`truth_prod_v2_inner`（3759/161）与长 truth（2120/199）的 recall/hard/precision_core/conservative/Jaccard；gated 子集（同长多单倍型/compound-hard）hard recall 相对基线提升（原型恢复 8 个基线漏检区域，目标 ≥6 且无 >2 新增漏检）。
- 两 run 一致性：eval742/all920 length/het-hom（`run_e2e.py` 或 Rust 输出 + `eval_common.py`）；分层报告 compound/hard/single/normal；门槛：全量不低于基线（v33/PRD-01 后），正常类别零回归；若 ungated 仍 704–706 < 基线 708，则仅保留 shadow/gated。
- 稳定性/子采样：同一扩增子重排 reads/子采样 80% 时 cluster/consensus 稳定；阈值敏感性（cluster size、merge gap、max_depth、snp 阈值）。
- 隔离/性能：单扩增子沙箱一致；无跨扩增子/跨 run 状态；两 run 全量 wall 不显著劣化（目标 <2× 现有发现，必要时 max_depth/去重保证）；`cargo test/clippy/fmt` 通过；默认路径输出 field-for-field 不变。

---

## 7. 风险与失败场景

1. **整体收益有限（高）**：图法原型整体与 d7 持平（truth 0.9779 vs 0.9785, e2e 704–706 vs 708），不能作为全量替换；必须定位为 gated 增量，先证明目标子集净收益。
2. **性能/实现成本（中高）**：全 read 对齐 611k 次（原型 CPU 65s Python）；Rust 必须 bit-parallel/banded/WFA + 唯一序列去重（12.5%），并对高深度扩增子设上限；自写 POA 复杂且易有长重复 collapse/边界错误，MVP 优先 affine+加权列/插入桶+polish。
3. **Truth 口径偏差/嵌合（中）**：truth 由长度簇列投票构建，本身可能嵌合（S18 PM08F hard 拆分后丢失；S09 PM14F 双方未恢复）；不能把 truth hard 提升简单等同真值；需人工复核案例与长 truth 交叉。
4. **阈值与 merge gap 敏感（中）**：`locus_merge_gap` 12→4 改变 recall/e2e；同长拆分增加 cluster 数（10,287 vs 4,094）易引入 run-specific 候选破坏 compound 求和。缓解：默认沿用原 merge gap、配合 PRD-01 valid_frac/locator 门控、gated 仅在明确缺陷位点启用、shadow 对照。
5. **flank-SNV 分相误触发（中）**：低深度/测序错误产生假 SNV 拆簇；Layer A 阈值需按数据校准，无高置信 SNV 时回退；只输出 phase 支持与标记，不强行改变区域数。
6. **等位长度接近（差 1 unit 2–6bp）与 stutter 混淆（中）**：聚类距离/min cluster 阈值需验证，保留原长度聚类候选仲裁；相邻等位不可被合并，也不能把 stutter 伪簇当独立单倍型。

---

## 8. 实施阶段与工作量

| 阶段 | 内容 | 人日 |
|---|---|---:|
| T1 | `tr_cluster`（slice/去重/距离/Ward/最小簇/outlier）+ 单测/golden | 2–3 |
| T2 | `poa_consensus`（轻量 affine/列/插入桶 + polish；可选 POA）+ 稳定性/golden | 2–3 |
| T3 | `haplotype` flank-SNV 分相 + 条件触发/回退 | 1–2 |
| T4 | `flank.rs` 新策略 shadow/gated 集成 + 兼容/诊断 + 性能回退（max_depth/去重） | 1–2 |
| T5 | 两 run 全量验证（truth/e2e/分层/稳定性/隔离/性能）+ 文档评审 | 1–2 |
| 合计 | | **7–12** |

---

## 9. 参考与证据路径

- 图/POA 调研与原型：`runs/job08_flank_research/graph_poa/REPORT.md`（`graph_pipeline.py`、`work/graph_v6_lg4.tsv`、`work/val_prod2_graph_v6*`、`work/e2e_graph_v6*`、`work/graph_v6_both.diag.jsonl`）
- 外部工具机制（TRGT cluster/purity/consensus、longTR/abPOA/racon、genotype_flank Layer A、HipSTR 等）：`runs/job08_flank_research/literature_survey/REPORT.md`
- MSA/边界/allele-aware 互补证据：`runs/job08_flank_research/msa_changepoint/REPORT.md`
- 诊断与基线：`runs/job08_flank_research/failure_analysis/REPORT.md`、`runs/job08_flank_methods/REPORT.md`、`runs/job08_flank_validation/VALIDATION.md`、`runs/job08_corn_genotyping_v33_prod_v4t_d7_flank_refine_uniform/`
- 代码：`ssr_region_ml_rs/src/flank.rs`、`src/ssr.rs`、`src/measure.rs`、`src/normalize.rs`、`src/primer_cluster.rs`、`src/pipeline.rs`
