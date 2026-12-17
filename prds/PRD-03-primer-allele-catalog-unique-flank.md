# PRD-03：Primer 端锚定 + 全扩增子等位基因目录与跨 Allele 精确 Flank（AlleleCatalog v1）

| 项 | 内容 |
|---|---|
| 状态 | 待评审（Phase 2/3，推荐分阶段 PRD；不建议全量直接替换 `prod_v4t_d7`） |
| 优先级 | P1（作为结构性/compound/hard 位点的可选增量策略） |
| 范围 | 新增 `flank-discovery` 策略（`prod_catalog_v1`）：primer 端修剪、whole-amplicon allele catalog、CIGAR/tract 测量模式、跨 allele LCP/LCS 与最小唯一 k-mer flank 发现、hybrid gating |
| 依赖 | 可与 PRD-01 共享 locate/gating 思路；独立模块，不改默认 `mode`/`prod_v4t_d7` 行为 |
| 预估工作量 | 12–13 人日（MVP→可评审 PR，约 2.5–3 周）；可选 per-allele 分支 flank 接入再 1–2 周 |
| 验收目标 | 默认行为零变化；catalog 独立模式“可选”达标（truth recall ≥0.89、precision_core ≥0.99、两 run 与 v33 持平）；hybrid gating 在不引入 compound 异常前提下取得 net 正收益（原型 702/724, 修 8 新 1，需统一 Rust 管线复核）；所有统计 per-run/per-amplicon 独立 |

---

## 1. 背景与问题

- 当前 `prod_v4t_d7` 的核心假设是“单参考/长度簇 consensus + 固定 flank anchor”；在以下场景失效：
  - **同长度不同单倍型/compound**：exact-length 聚类混合不同单倍型导致 consensus 嵌合，边界/区域数不稳（S09 PM30F、S19 PM07F 区域 12bp vs 40bp、S03 PM07F compound ±1bp 放大）。
  - **等位特异性边界/flank 变异**：现有 `homology_ok` 只对 coord_seq 做 15bp identity≥0.75 检查，不检查跨 allele 保守性与唯一性。原型在目标位点发现：现有 `homology_ok=1` 的 590/598 个 v33 flank 行中，扩增子级 **387/590（65.6%）** 被 catalog 标出至少一个区域边界变异或公共 flank<15bp——即旧 homology 存在“假自信”。
  - **低支持等位/结构 allele**：弱簇或稀有结构 allele 被固定 anchor 误映射到主 reads（S01 PM33F l0 支持 2.5% 但被用于 compound 求和；S01 PM27F l0 精确锚仅 5/294）。
- **关键数据事实（与任务背景假设不同）**：v33 的 `amplicut/*.fastq` **仍保留两端引物**（5' F、3' rc(R)），`trim_primer=false`；1,734 非空扩增子中 605,801/605,811 reads（99.998%）可按端部 ≤3 edits 修剪得到 insert（旧版 `runs/job08_corn_genotyping/amplicut` 才是已修剪 insert）。因此 primer 端可直接作为锚定与端部 flank 的保守来源；若未来上游改为已修剪 insert，需要 insert-only 回退模式。
- 原型验证（`runs/job08_flank_research/primer_allele_catalog/REPORT.md`）：
  - 全量 1734 扩增子：catalog 默认阈值中位 3 成员/覆盖 89.0% reads（严格 2/87.5%）；跨 allele LCS/LCP 中位 30bp（p25 8bp）；boundary_allele_specific 24.7%（严格 18.2%）；最小唯一 k-mer 中位 6bp，88–89% 侧可找到，read 精确唯一命中中位 99.6%。
  - Flank truth（3759/161 hard）：严格 LCP/LCS exact flank recall 0.676/hard 0.627/prec_core 0.930（截短+与旧 truth 定义冲突）；目录代表 flank+补回端部引物 recall **0.899/hard 0.845/prec_core 0.994**/Jaccard 0.990（低于 cluster d7 0.9785/0.9876/0.9959）。
  - 两 run 一致性（本地重算 v33 695/724 len、721/724 het）：catalog tract 696/724、717/724（修 22/29 但新增 21）；cigar 686/715；cigar+norm 679/711（盲目 normalize CIGAR 区间反而更差）；allele_tmpl_tract 694/716；**run-local 混合 gate（n_loci≥3 且 min_lcs<15 或 boundary_specific → catalog tract，否则 v33）702/724、721/724（eval742 718/738），修 8 新 1**。注意该 gate 在同一评估集上选择过且混合两条管线，存在选择乐观性。
  - 案例：S19 PM07F（v33 45/49 vs 74/77 het；catalog 两高支持等位，LCS/LCP=0，boundary 2 组，tract 两 run 43/74 一致）；风险案例 S09 PM30F（tract 两 run 一致 26/96，但 96 来自 93bp 低支持 allele compound tract 映射两 locus，一致≠正确）、S03 PM07F（compound ±1bp 放大 60/115 vs 60/114）。

---

## 2. 目标 / 非目标

### 目标
1. 新增 `prod_catalog_v1` flank 发现/测量策略：以 primer 端锚定 + whole-amplicon allele catalog 为骨架，不依赖固定 flank anchor 即可从目录比对/CIGAR/repeat-tract 得到 SSR 长度；兼容 `calls.tsv`/`flanks.tsv` 37 列与现有 genotype/EM/vec_counts 接口。
2. 用跨 allele LCP/LCS、boundary-allele-specific 分组、最小唯一 k-mer 替代/补充固定 flank：输出精确 flank 质量指标（公共 flank 长度、边界组、唯一 k-mer 及其 read 唯一命中率）与 per-allele 边界信息。
3. 以 run-local 特征 gating 接入：仅对本 run/本扩增子满足结构缺陷条件的位点使用 catalog 测量，其余保持现有路径；优先修复 compound/hard/allele-specific 位点与旧 homology 假自信。
4. 默认关闭（新策略/开关控制），不改变现有模式输出与测试。

### 非目标
- 不跨 run/跨扩增子共享任何目录、候选、投票、过滤统计。
- 不要求全量替换 `prod_v4t_d7`；不以 exact LCP/LCS 截短 flank 作为唯一输出（需保留代表/等位/引物扩展 flank 与回退）。
- 不重新设计分型模型（genotype.rs 原样）；不改 primer_cluster 流程。
- 不依赖外部 CLI/C++/Python；生产用纯 Rust 自实现（`rsedlib`、现有 `ssr.rs::find_ssr_hits_v09`、`normalize`、measure 约定）。

---

## 3. 方案设计

### 3.1 总体流程

```
per (run, barcode, primer) amplicon, isolated:
  1. primer_trim (configurable):
     若 reads 仍含引物：用 F/rc(R) 端 edlib HW(k<=3, slack 6) 修剪 -> insert；
     否则（已修剪）直接使用（insert-only 模式）。
  2. allele catalog 构建:
     精确 insert 序列计数（可先按 CIGAR 事件签名聚类消除测序错误变体）
     默认成员阈值 count >= max(3, 0.005*N)；严格为 max(5, 0.02*N)；max_catalog=32
     backbone 选择：最长高支持等位（count >= max(5, 0.30*max_count) 且长度 0.5-1.5*modal，平局 lex min）
     每个成员对 backbone 做全局 NW（edlib Global/Extended CIGAR），得 CIGAR + q2t 映射
  3. 目录 SSR 发现:
     对每个成员跑 v09 SSR finder（unit2-6, >=3 copies, dedupNested, min_span6）
     按 d7 风格合并 locus（hit_merge_gap=12, locus_merge_gap=12；可配 min12 用于长 SSR）
     保存每个 allele 自己的区域坐标 allele_regions
  4. 跨 allele 边界/flank 精确性分析（方案 B）:
     求每个区域边界两侧 30bp 的公共左后缀 LCS / 右前缀 LCP
     按边界相邻 10bp 分组检测 boundary_allele_specific
     枚举 k=6..25 求模板内唯一边界 k-mer（生产用 suffix automaton/SA+LCP）
     统计 reads 中 k-mer 命中率/恰好一次命中率（anchor 质控）
  5. 测量模式（4 种可配，默认 Tract；保留 CigarDiff 对照）:
     - CigarDiff: read 与最近模板 global CIGAR 的 SSR 区域 indel 差分
     - CigarNorm: CigarDiff + normalize（原型显示不稳健，不推荐默认）
     - Tract: read 内 v09 区域取与映射窗口最大重叠 span（默认）
     - AlleleTemplateTract: 选最近高支持模板（<=5）使用该 allele 坐标，缺失回退 backbone
  6. region 聚合与分型:
     多区域按 vec_counts 交给现有 genotype.rs phased sum；不修改分型规则
  7. 输出:
     calls.tsv 兼容；flanks.tsv 兼容 37 列（代表 flank / 可选 per-allele 分支）
     sidecar diagnostics: lcs_len, lcp_len, boundary_groups,
       boundary_allele_specific, unique_k_left/right, kmer_read_unique_frac,
       template_idx, allele_regions, catalog_members, coverage
```

### 3.2 Catalog 构建与测量细节

- **成员聚合**：精确序列计数易被测序错误变体膨胀 → 建议在 MVP 后加入“按 CIGAR 事件签名聚类 + 簇内 majority consensus”的成员去噪（保留 multiplicity），降低 boundary/LCP 失真。
- **backbone 选择**：最长高支持等位优先（`count ≥ max(5, 0.30*max)`，长度 0.5–1.5×modal，lex min 平局）避免低支持异常 allele 劫持；原型 CIGAR t30 686/724 vs t15 684 vs d7 676。
- **区域定义**：每成员独立找 SSR，保持各 allele 自身坐标（`allele_regions`），不强制投影到单一坐标；locus 合并沿用 d7 规则。
- **测量选择**：默认 `Tract`（696/724，与 v33 持平且修 22/29 但新增 21）；`CigarDiff` 可作诊断/回退；不要对 CIGAR 区间盲目 normalize（686→679）。
- **异常保护**：span > max_region_len(1500) 或 >3×mode 或跨多 locus 映射的 allele 丢弃/回退，防止低支持大 allele compound tract 映射两 locus（S09 PM30F 96bp 异常）。

### 3.3 跨 allele LCP/LCS 与最小唯一 k-mer（方案 B）

- **公共 flank**：对每个区域，取各 allele 边界两侧 30bp；计算左侧公共后缀长度 LCS、右侧公共前缀长度 LCP；当公共 flank <15bp 时标记低保守。
- **boundary_allele_specific**：按 `(left[-10:], right[:10])` 分组；≥2 组即标记等位边界特异（全量默认 24.7%、严格 18.2%；失败位点中很高）。
- **最小唯一 k-mer**：在模板内枚举 k=6..25 寻找边界处唯一子串；生产效率用 suffix automaton occurrence count 或 suffix array + LCP 邻域，O(L) 构建；统计 read 中命中率与唯一命中率（中位 99.6%）。用于：
  - 替代固定 24bp anchor 的短唯一锚（6–12bp 数据驱动）+ anchor 唯一性质控；
  - 输出 `unique_k_left/right`、`kmer_read_unique_frac` 诊断。
- **旧 homology 升级**：保留原 `homology_ok/l/r` 列语义不变（兼容），新增/诊断字段体现跨 allele 保守性、唯一性、边界组；当 `boundary_allele_specific` 时默认不额外发重复 flanks 行（保持一行/region），可按开关 `--catalog-branch-flanks` 生成 per-allele 分支（需后续 measure/genotyper 适配）。

### 3.4 Hybrid gating（run-local，避免全量替换）

- 原型门控：`n_loci ≥ 3 && (min_lcs < 15 || boundary_allele_specific)` 时该扩增子使用 catalog tract 结果，否则用现有 v33 结果；仅用本 run 本扩增子特征。
- 效果（原型，eval724/742）：v33 695/721（742：711/738）→ hybrid **702/721（742：718/738）**，修 8 新 1（新失败 S03 PM07F，compound ±1bp 放大）。
- 落地要求：
  - 在统一 Rust 管线中重新实现并验证（不能直接搬 Python 混合结果）；
  - 防选择乐观：按 primer 或 sample 分半调参 → 另一半复核；报告阈值敏感性；
  - 默认建议先以 `--flank-discovery prod_catalog_v1 --catalog-mode hybrid_shadow` 输出诊断，再决定是否允许 gated 采纳；
  - 若 gating 条件在本 run 特征上不稳定（如 compound 异常），回退现有 `prod_v4t_d7`。

### 3.5 输出兼容

- `calls.tsv`：字段/schema 不变，`coordinate=ssr_region`，region_summary 语义不变；phasing/vec_counts/genotype.rs 原样。
- `flanks.tsv`：37 列不变；新策略输出代表 25bp flank（端部不足可含 primer，记录 `flank_len_l/r`）；`homology_*` 保留旧口径；新信息放 sidecar（`catalog_loci.tsv` 或 diagnostics JSONL）。默认 `mode`/`prod_v4t_d7` 行为与输出保持 field-for-field 不变。

---

## 4. 参数默认值与配置

| 参数 | 默认 | 说明 |
|---|---:|---|
| `primer_trim_max_edits / slack` | 3 / 6 | 端部修剪；检测未修剪/已修剪自动或显式 `insert_only` |
| `min_catalog_reads / min_catalog_frac` | 3 / 0.005（严格 5 / 0.02） | catalog 成员阈值 |
| `max_catalog_size` | 32 | 最大成员数（按支持排序） |
| `backbone_min_support_frac` | 0.30 | 最长高支持等位；`len_band 0.5–1.5×mode` |
| `max_templates` | 5 | allele_tmpl 模式最近模板数 |
| `measure_mode` | Tract | 可选 CigarDiff/CigarNorm/AlleleTemplateTract |
| `min_ssr_len / hit_merge_gap / locus_merge_gap` | 6 / 12 / 12 | 与 d7 一致；长 SSR 可 min12 |
| `unique_k_min / max` | 6 / 25 | 最小唯一 k-mer 搜索范围 |
| `min_read_unique_frac` | 0.90 | 两侧唯一命中阈值，否则回退 15bp anchor |
| `lcs_lcp_flank_bp` | 30 | 跨 allele flank 比较窗口 |
| `min_public_flank` | 15 | 公共 flank 低保守阈值 |
| `boundary_specific_window` | 10 | 边界相邻碱基分组窗口 |
| `max_region_len` | 1500 | 异常 allele 防护 |
| `catalog_gate` | `hybrid` 原型条件（n_loci≥3 && (min_lcp/lcs<15 || boundary_specific)） | 须统一管线复核；默认先 shadow |

CLI/config 建议：
- `--flank-discovery prod_catalog_v1`（新枚举值，默认策略不变）
- `--catalog-measure-mode {cigar,tract,allele_tmpl_tract}`（默认 tract）
- `--catalog-gate {off,hybrid,shadow}`（默认 shadow/安全）
- `--catalog-branch-flanks <bool>`（默认 false）
- `--catalog-diagnostics <path>`

---

## 5. 纯 Rust 实现设计

| 模块 | 职责 | 关键结构/接口 |
|---|---|---|
| `src/allele_catalog.rs`（新增） | primer 修剪、catalog 构建、成员比对/映射、目录 SSR 发现、测量模式 | `CatalogConfig`, `CatalogMember { seq, support, cigar, edit_distance, q2t: Vec<u32> }`, `CatalogLocus { backbone_start/end, span, unit, motifs, allele_regions, template_idx, ... }`, `AmpliconCatalog { backbone, members, loci, n_reads }`；`build_catalog / discover_loci / measure_read` |
| `src/unique_kmer.rs`（新增） | 跨 allele LCP/LCS、boundary groups、最小唯一 k-mer | suffix automaton/SA+LCP；`lcp/lcs`, `boundary_groups`, `minimal_unique_kmer(template, boundary) -> (k, side)`；纯函数 |
| `src/flank.rs`（扩展） | 新策略入口、FlankRow 填充/兼容、sidecar 诊断 | `discover_prod_catalog_v1(...) -> (LocusMeasurement, Vec<FlankRow>, CatalogDiagnostics)`；保留 `discover_prod_v4t_d7` 不变 |
| `src/cli.rs` / `src/pipeline.rs`（修改） | 枚举/参数验证、任务路由、per-amplicon 并行、输出目录强制语义 | 新策略仅在显式选择时生效；每扩增子函数栈内完成，无跨 amp/run 共享 |
| 复用 | `ssr::find_ssr_hits_v09`、`rsedlib::edlib_align(Global/HW/Extended CIGAR)`、`normalize::find_canonical_tract`、measure/genotype 结构 | 不新增外部依赖 |

复杂度/内存：
- catalog 构建 O(U×edlib ~400bp)，U 为 exact 去重成员（≤32）；SSR 发现 O(5L×#catalog)；测量模式每 read ≤1–5 次 edlib HW，或复用每 read 缓存的 v09 区域；总 605k reads/两 run 预计 Rust 秒级；
- 单扩增子内存 <1MB；rayon 沿现有按扩增子并行；无跨扩增子缓存；
- 生产前必须对精确序列目录做错误变体去噪（否则目录膨胀放大边界/LCP 误差）——建议先做 CIGAR 事件签名聚类 + majority consensus 成员的迭代版本。

---

## 6. 验证与验收计划

### 6.1 单元/黄金测试
- primer 修剪（含已修剪 insert 回退）、catalog 阈值/backbone 选择、CIGAR q2t 映射、locus 合并、四种测量模式；
- 唯一 k-mer/LCP/LCS/boundary groups 与暴力实现对照；黄金案例：S19 PM07F（修复且两 run 一致）、S09 PM30F（异常 96bp 保护生效）、S03 PM07F（compound ±1bp 注意回退）、S01 PM07F（hard 遗留 per-run 差异不强行修）、S01 PM01F（边界 2bp 噪声）、S01 PM27F/S01 PM33F/S04 PM33F（低支持伪重复）。
- 默认 `mode`/`prod_v4t_d7` 输出在开关关闭时 field-for-field 不变。

### 6.2 指标与验收
- Flank truth：`validate_flanks_prod.py`（3759/161 hard）与长 truth（2120/199）；目录代表 flank+primer-ext 目标 recall ≥0.89 / hard ≥0.84 / prec_core ≥0.99（实測 0.899/0.845/0.994）；严格 exact LCP/LCS 仅作为诊断/短锚用途，不作为唯一输出（recall 0.676）；
- 两 run 一致性：eval724/eval742 与 all920 length/het-hom（`run_e2e.py` 或 Rust 生产输出 + `eval_common.py`），按 fail/hard/compound/normal 分层；catalog tract 单策略目标“不低于 v33 净水平且修复 compound 子集”；hybrid 目标净正收益（原型 702/724, eval742 718/738），统一 Rust 管线复核且无 compound 异常回归（S09 PM30F/S03 PM07F 必须无新增错误）；
- catalog 质量统计：成员覆盖、边界特异比例、唯一 k-mer 发现率与 read 唯一命中率、旧 homology 假自信率（65.6% 基线）；
- 隔离审计：单扩增子沙箱与全量逐字段一致；无跨扩增子/跨 run 统计；两 run 分别独立运行；
- 性能/内存：全量 wall ≤2× 现有发现；无显著内存膨胀；
- 防乐观过拟合：阈值/门控按 primer 或 sample 分半调参 + 交叉复核；报告选择敏感性；不把 eval742 当调参集。

---

## 7. 风险与失败场景

1. **退化/compound 边界不稳定（高）**：S09 PM30F（14+12 vs 18+18 vs 49；catalog tract 26/96 一致但异常）、S03 PM07F（60/115 vs 60/114）、S19 PM07F（12 vs 40）——compound 合并/拆分阈值与低支持结构 allele 映射易出错。缓解：异常 allele 保护（max_region_len/跨度/locus 数）、仅高支持结构模板参与、gated 只用于明确缺陷位点、失败回退 v33/模板。
2. **目录膨胀与测序错误变体（中）**：精确序列目录被错误变体膨胀，影响 backbone/LCP/测量。缓解：按 CIGAR 事件签名聚类 + majority consensus + multiplicity；限制 max_catalog。
3. **低支持结构 allele 劫持或误杀（中）**：门限过低引入异常（S09 PM30F），过高丢失稀有等位（truth hard 最低 cluster frac ~0.0053、9/161 hard 读支持≤5）。缓解：分层阈值/置信分级；先 shadow 模式和 diagnostics。
4. **严格 exact flank 截短（中）**：纯 LCP/LCS 截短与旧 truth 定义冲突且唯一 k-mer 可能落在退化的 homopolymer/重复侧翼。缓解：默认输出目录代表/primer-extended flank；短唯一锚仅用于 anchor 质控/可选模式；保留旧列语义。
5. **Compound 求和放大 ±1bp 噪声（中）**：与 PRD-01/02 一致，需统一 canonical 边界规则与联合相位模型；catalog 不独自解决。
6. **Primer 保留假设变化（中）**：上游若开启 `trim_primer=true`，需自动检测或 `insert_only` 模式；端部 flank 补回引物策略需相应调整。
7. **Gating 选择乐观/混合管线偏差（高）**：原型 hybrid 在同套评估数据上设计且混用 Python/Rust 配置；必须在统一 Rust 管线重做并用独立划分验证，否则收益可能不成立。

---

## 8. 实施阶段与工作量

| 阶段 | 内容 | 人日 |
|---|---|---:|
| P1 | primer 修剪（含 insert-only 检测）+ catalog 构建/去噪 + 单测/golden | 2 |
| P2 | 目录 SSR 发现/坐标映射/合并 + 跨 allele LCP/LCS/boundary groups + unique k-mer | 3 |
| P3 | Rust 测量模式（Cigar/Tract/AlleleTemplateTract）+ 异常保护 + 回退 | 2 |
| P4 | CLI/策略枚举、calls/flanks 兼容、sidecar diagnostics、隔离/兼容测试 | 3 |
| P5 | 两 run 全量 benchmark、hybrid 门控统一管线复核、分半验证、文档/评审 | 2–3 |
| 合计 | | **12–13**（可选 per-allele 分支 flank 接入 measure/genotyper +1–2 周） |

---

## 9. 参考与证据路径

- 调研与原型：`runs/job08_flank_research/primer_allele_catalog/REPORT.md`（`catalog_proto.py`、`eval_proto.py`、`proto_probe_all/`、`proto_full_t30*/`、`flank_eval/`、`target_loci_unique.tsv`）
- 诊断与失败归类：`runs/job08_flank_research/failure_analysis/REPORT.md`（A 类弱簇/同源、B 类 compound/边界、C 类模型分层）
- 逐 read 投影/门控互补：`runs/job08_flank_research/read_boundary_voting/REPORT.md`
- 外部机制（STRling/sawfish/TRGT/ExpansionHunter unique k-mer、primer/flank 保守性、structured repeat）：`runs/job08_flank_research/literature_survey/REPORT.md`
- 基线报告与数据：`runs/job08_flank_methods/REPORT.md`、`runs/job08_flank_validation/VALIDATION.md`、`runs/job08_corn_genotyping_v33_prod_v4t_d7_flank_refine_uniform/`、`/data1/ccs_data/2026Q4-tianchengweilai/corn-primer.csv`
