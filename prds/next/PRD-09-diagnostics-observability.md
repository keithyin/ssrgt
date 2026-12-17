# PRD-09：诊断与可观测性产品化（DiagnosticsObservability v1）

| 项 | 内容 |
|---|---|
| 状态 | 待评审（P1，可与 PRD-06/08 并行；贯穿后续所有工作） |
| 优先级 | P1 |
| 范围 | 统一 run-local 诊断 sidecar、稳定 schema、离线两 run 对比 QC 报告；不改分型/flank 决策，不做运行时跨 run 筛选 |
| 依赖 | PRD-05（评测口径）；可复用 PRD-01 `flank_reliability`/`boundary_diagnostics`、PRD-03 `catalog_diagnostics`/`unique_kmer`、PRD-04 `trslice_diagnostics` 的字段 |
| 预估工作量 | 4–6 人日 |
| 验收目标 | 每次生产运行可输出一份稳定 schema 的 per-locus QC sidecar；离线 QC 报告能列出高风险位点且与真实不一致位点显著富集；默认关闭/附加输出时 calls.tsv/flanks.tsv 字节不变；审计证明主程序不含跨 run 逻辑 |

---

## 1. 背景与问题

- 本轮研究/实现产生了大量有价值的诊断信号，但它们散落在不同位置且格式不统一：
  - PRD-01：`diagnostics_<run>.jsonl` 与 `boundary_diagnostics_<run>.tsv`（valid_frac、anchor_frac、support_frac、phase_snap、flank 可靠性等）；
  - PRD-03：`catalog_diagnostics_<run>.jsonl`（LCP/LCS、最小唯一 k-mer、boundary_allele_specific、hybrid gate 决策）；
  - PRD-04：`trslice_diagnostics_<run>.jsonl`；
  - 离线分析脚本：`runs/job08_flank_research/failure_analysis/*.py`、`read_boundary_voting`、`model_in_loop` 等。
- 实证价值高：例如 flank-pair 不对称位点 79.2% 两 run 不一致，而对称位点仅 1.4%；`valid_frac≥0.09` 可改善一致性但会损失 hard recall（0.94→0.75）；catalog 发现旧 `homology_ok` 存在 65.6% 假自信。这些信号应固化为**可重复产出的质检报告**，而不是一次性分析产物。
- 关键约束：这些信号中的跨 run 对称性**只能离线使用**，不得进入生产程序的运行时候选生成/过滤/分型（共同硬约束）。需要结构性隔离防止误用。
- 此外 PRD-01/03 的 strict/hybrid 门控已证明会影响 hard recall 或 compound 异常（如 S09 PM30F 26/96），因此默认应采用“标注/报告”而不是硬过滤。

## 2. 目标 / 非目标

### 目标
1. 定义并实现 **QC diagnostics schema v1**（JSONL + TSV 视需要），每 run 每 locus 一行/一条，run-local，字段包括但不限于：
   - **flank/边界**：candidate source（template_ssr/cluster/catalog）、anchors（exact/fuzzy 比例、多位置率）、`valid_frac`、`support_frac`、boundary source/置信度、`phase_snap` 标记；
   - **等位/catalog**：cross-allele LCP/LCS、最小唯一 k-mer、`boundary_allele_specific`、catalog 成员数/选择原因；
   - **分型/call**：`minor_frac`、`minor_reads`、`near_half_flag`、`adj_minor_req`、`n_regions`、`region_phasing`、`weak/hard/ref0` 标记、`no_call` 原因；
   - `schema_version`、`git_sha`、`run_id`、per-locus 输入 stats 摘要。
2. CLI 新增可选输出（例如 `--qc-report <path>` 或 `--diagnostics-schema qc_v1`），默认行为与输出不变；写入遵守所有权/`--force` 语义。
3. 提供**独立离线**工具（不得被主程序调用）`eval/qc_compare.py`：
   - 输入两 run 的 calls + QC sidecar；
   - 输出：flank-pair 对称率、字段相关性/富集统计、不一致位点风险排序（按 run-local 信号加权，不读取对侧 run 的信息参与排序，只做后期关联）、HTML 摘要（可附在 PRD-05 报告或独立页）；
   - 明确在报告中标注“离线诊断，不得用于生产筛选”。
4. 提供阈值/风险分级建议（info/warn/flag），用于人工复核与后续 PRD 的触发条件，不默认 suppress 任何位点。
5. 隔离审计与测试：主链路（flank discovery → measure → genotype）不得读取另一 run 的文件或目录；`cargo test` 增加/复用隔离性与确定性测试。

### 非目标
- 不改变任何默认分型/flank 决策与阈值（PRD-01 的 strict 门控仅作为可选开关保留，不进入默认）；
- 不做 UI/网页服务，仅生成静态 HTML/TSV/JSONL；
- 不合并 PRD-01~04 的代码实现（代码统一归 PRD-10），本 PRD 只统一诊断输出 schema 与离线报告。

## 3. 方案设计

### 3.1 QC schema v1

建议按 locus 聚合为 JSONL（每行 `{run_id, barcode, primer, schema_version:"qc_v1", ...}`）并可选输出扁平 TSV 方便表格查看：

```
# 字段分组（命名对齐现有代码，服务端向后兼容）
flank:
  strategy, anchor_exact_frac, anchor_fuzzy_frac, multi_pos_rate,
  valid_frac, n_anchored, n_valid_reads, support_frac,
  reliability_flags[], phase_snap, cluster_support, ref_detected
boundary:
  source, confidence_l, confidence_r, multimodal, boundary_policy
catalog:
  n_members, lcp_len, lcs_len, min_unique_kmer, boundary_allele_specific,
  gate_decision
call:
  minor_frac, minor_reads, primary_frac, near_half_flag, adj_minor_req,
  weak_hard_flag, n_regions, region_phasing, no_call_reason
meta:
  schema_version, git_sha, run_id, bin_sha256
```

### 3.2 生成路径

- 在 `pipeline.rs` 组装每 locus 的诊断结构（已有 `--diagnostics` JSONL，可扩展新字段或新增 `--qc-report`）；
- 字段来自各模块对外暴露的只读诊断结构：`flank_reliability`、`boundary_vote`、`allele_catalog`、`unique_kmer`、`genotype.rs` 新增诊断（PRD-07 的 `minor_frac/near_half_flag` 等）；
- 不改变 `calls.tsv`/`flanks.tsv` 列；若某些字段需要从现有结构重算，需保证无副作用；
- schema 版本化：字段只增不改；版本升级写 changelog。

### 3.3 离线 QC 报告

- `eval/qc_compare.py --run1-sidecar ... --run2-sidecar ... --calls1 ... --calls2 ... --out <dir>`：
  - 输出 `qc_summary.json`（对称率、分层统计、富集表）、`qc_risk_ranking.tsv`（每 locus 的 run-local warning 计数/字段值）、`qc_report.html`；
  - 风险排序只基于各 run 自身的 QC 字段（例如两 run 各自是否有 `valid_frac < 0.09`、`near_half_flag`、`boundary multimodal` 等），关联结果仅用于评估该信号是否有效；
  - 报告显著位置标明禁止用于运行时。
- 与 PRD-05 的关系：`run_eval.py` 可调用 `qc_compare` 作为附加模块，但失败不得阻塞主一致性报告。

## 4. 参数默认值

| 参数 | 默认 | 说明 |
|---|---|---|
| `--qc-report` | 关闭 | 开启时写侧车文件，不影响 calls/flanks |
| `valid_frac` 告警阈值 | 0.09（参考 PRD-01） | 仅 alert，不门控 |
| 多位置率告警 | >5% | 参考 failure_analysis 建议 |
| anchor exact/fuzzy 低告警 | exact/fuzzy <0.8 的行 | 参考 failure_analysis |
| boundary motif 污染告警 | 存在邻近 motif 残留 | 诊断输出 |

## 5. 纯 Rust 实现设计

- 新增模块建议 `src/qc_diagnostics.rs`（或扩展现有 diagnostics 输出），只组装/序列化只读结构；JSON 输出使用现有依赖（搜索 `serde_json` 是否已可用；若无则手工写 JSON 或复用现有 `--diagnostics` 写法）；
- 确定性排序（按 barcode/primer）；每 run 独立，无跨目录读取；
- 性能：序列化开销目标 <5% wall time；
- 默认关闭时不影响输出与 golden。

## 6. 验证与验收计划

### 6.1 Schema 与兼容
- schema 文档 + 单测：字段齐全、顺序稳定、缺失字段用 `null`/明确值；
- 开关关闭时现有 golden/字节输出不变；
- 旧 JSONL 读取方兼容（只增字段）。

### 6.2 离线报告有效性验证
- 在 v15 与 v41/PRD 输出上生成 QC sidecar 与离线对比报告；
- 风险排序的 recall/enrichment：高风险集合（如 top 20 或 warning 位点）覆盖实际不一致位点的比例显著高于随机（目标：较基线提升，例如 top-20 覆盖 ≥ 70% 残余不一致位点——在 v15 仅 10 个不一致条件下需按实际数据校准并明确报告）；
- flank-pair 对称率等统计与 failure_analysis 已知数字一致（96.7% 等，按当前 run 更新）。

### 6.3 隔离与审计
- 单扩增子沙箱测试：分别用单文件与全量输入运行，per-locus QC 字段逐字段一致；
- 静态/动态审计：主程序无跨 run 输入路径；线程数无关确定；
- 性能回归 <1.05×。

## 7. 风险与失败场景

1. **跨 run 信息泄漏到运行时**：严格把离线工具放在 `eval/`，并加测试/代码审查检查主 crate 不依赖 `eval/` 且不读第二 run 文件。
2. **诊断字段被误当作门控使用**：在报告/README/CLI help 里明确默认不 suppress；PRD-01/03 的 strict/hybrid 门控保留为 opt-in 并单独评测。
3. **schema 膨胀/维护成本**：只纳入已验证有效或已实现的字段，字段按分组命名，加 schema_version 与弃用流程。
4. **小样本统计波动**：富集/召回目标需基于实际 run 数据设定，勿把一次观测数字写死为普遍规律。
5. **序列化性能**：per-locus 大字段（raw_len_counts 等）不重复放入 QC sidecar，保留在原 diagnostics JSONL 中引用。

## 8. 工作量与实施阶段

| 阶段 | 内容 | 人日 |
|---|---|---:|
| S1 | QC schema v1 定义 + 字段映射（flank/boundary/catalog/call） | 1–1.5 |
| S2 | Rust 侧组装、CLI、序列化、兼容回归 | 1–1.5 |
| S3 | 离线 `qc_compare.py` + HTML/TSV 输出 + 富集验证 | 1–1.5 |
| S4 | 隔离/确定性/性能审计、文档与开关验证 | 0.5–1.5 |
| 合计 | | **4–6** |

## 9. 参考与证据路径

- PRD-01 诊断：`prds/PRD-01-flank-reliability-gating.md`、worktree commit `3bdbcb6`（`boundary_vote.rs`、`flank_reliability.rs`、`evidence: runs/job08_prd01_flank_reliability_eval/boundary_diagnostics_*.tsv`）
- PRD-03 诊断：`runs/job08_prd03_allele_catalog_eval/catalog_diagnostics_*.jsonl`、`ssrgt/src/allele_catalog.rs`、`src/unique_kmer.rs`
- PRD-04 诊断：`runs/job08_prd04_trslice_eval/trslice_diagnostics_*.jsonl`
- 信号证据：`runs/job08_flank_research/failure_analysis/REPORT.md`（flank-pair 不对称 79.2% vs 1.4%、anchor 统计）、`read_boundary_voting/REPORT.md`（valid_frac）、`primer_allele_catalog/REPORT.md`（homology 假自信 65.6%）
- 现有输出：`runs/job08_prd01_flank_reliability_eval/diagnostics_*.jsonl`、`runs/job08_corn_genotyping_v15_flankdiscovery_mode/diagnostics_*.jsonl`
