# PRD-10：flank 框架实现统一与参数清理（FlankFrameworkConsolidation v1）

| 项 | 内容 |
|---|---|
| 状态 | 待评审（P2，收益收敛后的工程整理） |
| 优先级 | P2 |
| 范围 | `ssrgt/src/` 中 flank/边界/catalog/trslice 模块的接口统一、flag 清理、golden/测试体系与文档 |
| 依赖 | PRD-06（确定保留策略）、PRD-09（诊断 schema）、PRD-11（决定 PRD-02/04 去留） |
| 预估工作量 | 5–8 人日 |
| 验收目标 | 默认路径行为字节级不变；flag/策略数量显著收敛并文档化；重复边界/canonical 函数合唯一实现；`cargo test/clippy/fmt` 全绿；CI 含确定性与隔离回归 |

---

## 1. 背景与问题

- 本轮四个 PRD 在独立 worktree 分支各自实现了大量功能，合并到主线后形成多套并行模块与接口：
  - PRD-01（`3bdbcb6`）：`boundary_vote.rs`（934 行）、`flank_locator.rs`（534 行）、`flank_reliability.rs`（235 行），并修改 `flank.rs`（+483）、`cli.rs`（+213）、`pipeline.rs`（+249）等；
  - PRD-02（`34be7c1`）：`allele.rs`、`changepoint.rs`、`msa_profile.rs`、`motif.rs`，`flank.rs` +1244 行，`normalize.rs` +423 行；
  - PRD-03（`098d70e`）：`allele_catalog.rs`（2372 行）、`unique_kmer.rs`（352 行），`cli.rs` +146；
  - PRD-04（`5d4d3a9`）：tr_cluster/poa 等模块与 `prod_trslice_v1` 策略。
- 四套实现各自维护：
  - canonical repeat-tract 边界规则（`flank.rs`、`normalize.rs`、`ssr.rs`、`module` 内各有实现/修补）；
  - diagnostics 输出格式与 sidecar 文件；
  - CLI flag 命名与默认值（数十个新 flag，如 `--catalog-*`、`--msa-*`、`--trslice-*`、`--flank-*`）。
- 历史问题：
  - `hp_tr_finder` 最小拷贝数 3→2（`5775d95`）导致 golden fixture 大面积过期，PRD-03 提交中刷新了 `flank_cases.json`/`ssr_cases.json`；
  - 策略重命名遗留（`mode`→`template_ssr`、`prod_v4t_d7`→`cluster_consensus`）需要文档/CLI help 清晰；
  - `eval`/分析脚本散落在 `runs/` 下，难复现（PRD-05 部分解决）。
- 验收与维护成本高：新增一个策略需要改 CLI、pipeline、docs、tests 多处；诊断接口不统一阻碍 PRD-09 落地。

## 2. 目标 / 非目标

### 目标
1. 清理/收敛策略与 flag：
   - 保留：`template_ssr`（默认）、`cluster_consensus`（legacy/对照，若 PRD-06 确认）以及经 PRD-06/11 证明值得保留的 opt-in 策略；
   - 其余实验性策略/flag 标记 `experimental`（可通过 `--experimental` 或 feature/子命令隐藏，或从默认 help 降级），删除无引用/已验证无效的组合（需 PRD-06/11 结论）；
   - 所有保留 flag 写清默认值、适用策略、依赖关系，生成 flag 清单文档。
2. 抽取共享核心：
   - 统一 canonical repeat-tract 边界函数（单一实现，供 flank/normalize/ssr/measure 共用）；
   - 统一 flank anchor 定位接口（复用 PRD-01 `flank_locator`）；
   - 统一诊断结构/输出（对接 PRD-09 QC schema）；
   - 统一模板标识/长度规则（对接 PRD-08）。
3. 测试与质量门禁：
   - 刷新/补全 golden fixtures（以当前 2-copy finder 行为为准，PRD-03 已刷新部分，需核对覆盖）；
   - CI：`cargo test`、`clippy`、`fmt`；默认配置输出快照（calls/flanks 对固定小数据字节一致）；线程 1 vs N 确定性；单扩增子沙箱隔离；
   - 补关键模块单测覆盖。
4. 文档：`ssrgt/README.md` 更新策略矩阵、默认 profile、所有新 flag、诊断 schema 链接、弃用说明。

### 非目标
- 不改变任何默认/推荐 profile 的算法行为与数值结果；
- 不删除历史分支/提交；
- 不重写评测工具（PRD-05）；
- 不引入新算法（PRD-06/07/08/11 负责）。

## 3. 方案设计

### 3.1 模块归并建议

```
src/
  flank.rs                  # 策略入口（template_ssr / cluster_consensus / ...）
  flank_locator.rs          # 统一 anchor 定位（来自 PRD-01）
  boundary.rs               # 统一 canonical boundary 规则 + phase_snap
  flank_reliability.rs      # valid_frac / 可靠性诊断
  boundary_vote.rs          # per-read 投影观测（若保留）
  allele_catalog.rs         # 仅当保留 prod_catalog_v1
  unique_kmer.rs            # catalog 诊断（挂到 PRD-09 schema）
  msa.rs / allele.rs / ...  # 仅当 PRD-11 确认保留，否则归档/移除
  tr_cluster.rs / poa.rs    # 同上
  qc_diagnostics.rs         # PRD-09 统一输出
```

### 3.2 Flag 清理流程

1. 列出全部 CLI flags 与策略矩阵（脚本生成 `--help` 快照）；
2. 按 PRD-06/11 的结论分类：keep / default-profile / legacy / experimental / remove；
3. 删除或隐藏；更新 `cli.rs` 与测试；
4. 保持旧 flag 的显式报错/提示（如重命名则给迁移提示，不静默改变行为）。

### 3.3 回归保护

- 快照测试：固定小 FASTQ+primers 在默认 profile、各保留策略下的 calls/flanks 输出 hash；
- fixture 刷新规范：任何改变核心行为（如 copy 数）的提交必须同步刷新并解释 golden 差异；
- 性能基准（可选）：记录两 run 全量耗时基线。

## 4. 参数默认值

本 PRD 不新增算法参数；所有默认值保持 PRD-06 确定的 profile。删除/隐藏的 flag 在文档中列出替代方案。

## 5. 纯 Rust 实现设计

- 仅 Rust 代码与文档；
- 优先小步提交：先抽共享函数并保持字节一致，再清理 flag，再更新文档/测试；
- 模块拆分保持 per-amplicon 独立与确定性（无全局可变状态）。

## 6. 验证与验收计划

- 默认 profile 与保留策略在 PRD-05 固定基准上指标与清理前完全一致（0 差异）；
- 快照/确定性/隔离测试通过；`cargo test`、`clippy -D warnings`、`fmt --check` 通过；
- flag 数量统计（如保留策略下新 flag 减少 ≥30% 或移至 experimental）并经评审确认；
- 文档：策略矩阵、默认 profile、弃用/迁移说明、诊断 schema 链接完整。

## 7. 风险与失败场景

1. **清理误删实际有用的实验能力**：所有删除基于 PRD-06/11 结论，保留 experimental 隐藏开关；分阶段提交便于回滚。
2. **重构改变默认输出**：字节级快照与固定基准指标双保险；不合那就回退。
3. **golden fixture 刷新掩盖真实退化**：每次刷新必须附差异说明；PRD-05 基准作为最终裁判。
4. **跨 PRD 合入冲突**：PRD-01~04 位于独立 worktree 分支，需先合入/挑选保留部分；建议按 PRD-06/11 结论合入，不先合并全部实验代码。

## 8. 工作量与实施阶段

| 阶段 | 内容 | 人日 |
|---|---|---:|
| S1 | 模块/flag 清单与分类评审（依赖 PRD-06/09/11 结论） | 1 |
| S2 | 共享核心抽取（canonical boundary / locator / diagnostics schema）并保持行为一致 | 2–3 |
| S3 | flag 清理/experimental 隐藏 + 测试/golden 刷新 | 1.5–2.5 |
| S4 | 文档、快照/CI/性能基线、评审 | 0.5–1.5 |
| 合计 | | **5–8** |

## 9. 参考与证据路径

- 各 PRD 实现提交：`3bdbcb6`（PRD-01）、`34be7c1`（PRD-02）、`098d70e`（PRD-03，含 golden fixture 刷新）、`5d4d3a9`（PRD-04）
- CLI 与文档：`ssrgt/src/cli.rs`、`ssrgt/README.md`
- 历史重命名与修复：`31ce7d3`（`mode`→`template_ssr`）、`7598023`（`prod_v4t_d7`→`cluster_consensus`）、`5775d95`（repeat copies 3→2）
- 测试：`ssrgt/tests/`、`tests/fixtures/`
- 诊断 schema：`prds/next/PRD-09-diagnostics-observability.md`
