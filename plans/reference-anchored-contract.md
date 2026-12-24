# Reference-Anchored Flank Discovery — 实施契约

分支：`feat/reference-anchored-flank-discovery`
目标：新增 `--flank-discovery reference_anchored` 策略 + `--reference-fasta <FILE>` 输入。
用外部 reference 扩增子序列引导 SSR region 发现与 flank 提取，再用这些 flank 对 reads 做锚定测量，输出 `calls.tsv` + `flanks.tsv`。

---

## 1. 命名与匹配规则（已确认）

- `corn-primer.csv` 保持不变：`PM01F` / `PM01R` 格式。
- `amplicut::load_primers` 会把 `PM01F`/`PM01R` 自动 strip 成 `PM01`（见 `inputs.rs` 测试 `load_primer_names_wide_table_strips_trailing_f`）。
- 因此 `ssrgt` 内部 primer 名 = `PM01` ... `PM40`。
- Reference FASTA header 第一个 token 必须等于内部 primer 名：
  - 原文件：`>PM01_bnlg439w1 chr1:...`
  - 改名后：`>PM01 chr1:...`
- 已生成改名文件：`/data1/ccs_data/2026Q4-tianchengweilai/corn-amplicon-seq.renamed.fasta`
- 匹配逻辑：**直接相等匹配** `ref_header_first_token == primer_name`。

## 2. CLI 接口

新增：

```rust
#[derive(ValueEnum)]
pub enum FlankDiscovery {
    ...
    /// Reference-anchored SSR region discovery from an external reference amplicon FASTA.
    #[value(name = "reference_anchored")]
    ReferenceAnchored,
}

#[arg(long, value_name = "FILE")]
pub reference_fasta: Option<PathBuf>,
```

校验（`Cli::validate`）：
- 若 `flank_discovery == ReferenceAnchored` 且 `reference_fasta.is_none()` → 报错。
- 若 `reference_fasta.is_some()` 且 `flank_discovery != ReferenceAnchored` → 报错（或警告，建议报错保持一致性）。

## 3. 核心流程

对每个 `(barcode, primer)` locus：

1. 读取 reads（`inputs::read_fastq_seqs`）。
2. 从 reference FASTA 加载该 primer 对应的 reference 序列。
3. 在 reference 序列上发现 SSR：
   - `ssr::find_ssr_hits_v09(ref_seq)` 得到 `SsrHit` 列表。
4. 用 `measure::build_region_specs(ref_seq, &hits, &params)` 构造 `RegionSpec`（anchor 从 reference flank 来）。
5. 用 `measure::measure_locus(&seqs, Some(ref_seq), &hits, &params)` 对 reads 做锚定测量。
6. 从 measurement 生成 `FlankRow`（参考 `flank::template_ssr_flanks_from_measurement` 或新增函数）。
7. 返回 `(LocusMeasurement, Vec<FlankRow>)`。

注意：`measure_locus` 内部会调用 `build_region_specs`，所以步骤 3-4 实际上可以合并——直接传 `hits` 给 `measure_locus`，让它内部 build specs。但为了 flanks.tsv 输出，我们需要 region specs 来提取 flank。因此：

- 方案：调用 `measure_locus` 得到 measurement（含 regions），然后从 `measurement.regions` 提取 flank（类似 `template_ssr_flanks_from_measurement`）。

## 4. FlankRow 填写规范

`flank_source` 统一填 `"reference"`。

其他列：
- `barcode`, `primer`, `region_id`：与现有策略一致（`region_id = "<primer>_l<idx>"`）。
- `left_flank`, `right_flank`：从 reference 序列的 region 两侧各取最多 25 bp（与 `template_ssr_flanks_from_measurement` 一致）。
- `span`, `unit`, `motif`：从 region spec 来。
- `n_reads`：measurement.n_reads。
- 其余统计列（support, anchor_support_reads, cluster_support 等）：留空或按 `template_ssr` 方式只填必要列。

## 5. 文件与模块划分

| 文件 | 变更 | 负责 Agent |
|---|---|---|
| `ssrgt/src/cli.rs` | 新增 enum variant + CLI 参数 + 校验 | Agent A |
| `ssrgt/src/reference.rs` | 新增：FASTA 解析、primer 匹配、reference region 发现 | Agent B |
| `ssrgt/src/pipeline.rs` | 新增 `measure_task_reference_anchored` + 分发 | Agent C |
| `ssrgt/src/flank.rs` | 可选：新增/扩展 flank row 构造函数 | Agent C |
| `ssrgt/tests/reference_anchored_e2e.rs` | 新增 e2e 测试 | Agent D |
| `ssrgt/docs/input_output.md` | 更新文档 | Agent E |

## 6. 测试数据

- Reference FASTA：`/data1/ccs_data/2026Q4-tianchengweilai/corn-amplicon-seq.renamed.fasta`
- Primer CSV：`/data1/ccs_data/2026Q4-tianchengweilai/corn-primer.csv`
- 真实 FASTQ 输入目录：`/data1/ccs_data/2026Q4-tianchengweilai/20261208_260202Y0006_Run0001_called_barcode_v4_new_model_gapaffine/demuxed/`
  - 文件：`Adaptor-barcode249-2.fastq` 等
- 已有对照 run：`/home/ubuntu/rocyin/projects/ssrgt/runs/job08_corn_genotyping_v40_mode_flank_refine_shared/run_20261208_Run0001/`

## 7. 验收标准

1. `cargo test` 全过（含新增测试）。
2. `cargo build --release` 成功。
3. 用真实数据跑通：
   ```bash
   ssrgt -p corn-primer.csv -o out \
     --flank-discovery reference_anchored \
     --reference-fasta corn-amplicon-seq.renamed.fasta \
     /data1/ccs_data/2026Q4-tianchengweilai/20261208_.../demuxed/Adaptor-barcode249-2.fastq
   ```
4. `calls.tsv` 和 `flanks.tsv` 都有合理输出（非空、列结构正确）。
5. 现有策略（`template_ssr` / `cluster_consensus` / `prod_catalog_v1`）行为不变（回归测试）。