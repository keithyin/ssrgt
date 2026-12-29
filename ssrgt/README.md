# ssrgt

Pure-Rust migration of `pipeline/ssr_region_ml`: SSR-region panel-kernel
genotyping from demultiplexed per-barcode FASTQ files and a primer table.

The Python package under `pipeline/ssr_region_ml` remains unchanged as the
behavioral reference and test baseline.

## Documentation

- [docs/input_output.md](docs/input_output.md): detailed input/output formats,
  CLI arguments, output directory layout and field schemas.
- [docs/analysis_logic.html](docs/analysis_logic.html): analysis algorithm
  walkthrough.

## Usage

```bash
ssrgt -p primers.csv -o out_dir barcode1.fastq barcode2.fastq
ssrgt -p primers.csv -o out_dir /path/to/demuxed_dir
ssrgt -p primers.csv -o existing_nonempty_dir --force input.fastq
ssrgt -p primers.csv -o out_dir --diagnostics diag.jsonl input.fastq
ssrgt -p primers.csv -o out_dir --flank-discovery cluster_consensus input.fastq
ssrgt -p primers.csv -o out_dir --repeat-normalize false input.fastq
ssrgt -p primers.csv -o out_dir --modal-guard false input.fastq
ssrgt -p primers.csv -o out_dir --primer-cluster-filter true input.fastq
ssrgt -p primers.csv -o out_dir --het-refine true input.fastq
```

- `-p/--primers`: wide (`forward_name,forward_seq,reverse_name,reverse_seq`) or
  long (`name,forward,reverse`) primer table. Parsing is delegated to
  `amplicut::load_primers`; wide tables drop a trailing `F`/`f` from the
  forward primer name, and that canonical name is used for the `primer` column.
- `-o/--out_dir`: must be empty/non-existent unless `--force` is given.
  `--force` replaces only the outputs owned by this pipeline
  (`<out_dir>/amplicut`, `<out_dir>/calls.tsv`, and `<out_dir>/flanks.tsv`).
- `--flank-discovery`: SSR flank discovery strategy (default `prod_catalog_v1`,
  PRD-03 primer-anchored whole-amplicon allele catalog); alternatives are
  `template_ssr` (existing template + template-SSR discovery) and
  `cluster_consensus` (per-amplicon allele-cluster consensus discovery,
  built-in fixed profile).
- `--repeat-normalize <BOOL>`: enable/disable stage-2 read-level SSR repeat
  boundary normalization (default `true`). Applies to both `template_ssr` and
  `cluster_consensus`. Use `--repeat-normalize false` to reproduce stage-1 anchor
  counts.
- `--split-ssr-regions <BOOL>`: for `reference_aligned` only (default
  `false`). When `true`, each resolved SSR hit is emitted as an independent
  region even when hits touch or overlap (e.g. with `--hit-merge-gap 0`, no
  compound `motif1;motif2` region is formed); each region keeps its own repeat
  unit, so projection measurement and the panel error kernel are applied per
  region. The group-level "at least one constituent has >= 3 copies" filter is
  unchanged. Rejected for other flank-discovery strategies.
- `--disjoint-ssr-regions <BOOL>`: for `reference_aligned` with
  `--split-ssr-regions true` (default `false`). When `true`, each retained SSR
  hit group is decomposed into a canonical non-overlapping tiling of
  phase-aligned pure-motif subsegments by dynamic programming (maximizing
  covered reference bp). Every emitted region keeps its own motif/unit and no
  reference base belongs to two regions; short phase residuals that cannot be
  tiled remain non-SSR spacers. Requires `--split-ssr-regions true`.
- `--modal-guard <BOOL>` / `--modal-margin-per-read <F64>`: hom-region modal
  fallback guard (default `true`, threshold `0.05` nats/read); see the section
  below. Applies to both `template_ssr` and `cluster_consensus`.
- `--primer-cluster-filter <BOOL>`: enable the optional primer mismatch-cluster
  consensus identification and paralog/off-target routing stage between
  `amplicut` and SSR measurement (default `true`; set `false` to disable; see
  the section below).
  Stage thresholds: `--primer-cluster-min-reads` (10),
  `--primer-cluster-consensus-frac` (0.80),
  `--primer-cluster-signature-frac` (0.80),
  `--primer-cluster-paralog-identity` (0.90),
  `--primer-cluster-allele-identity` (0.95),
  `--primer-cluster-cross-sample-presence` (0.80),
  `--primer-cluster-output-dir` (default `<out_dir>/primer_cluster`),
  `--primer-cluster-review-in-genotyping` (default `false`), and `--run-id`
  (default derived from `<out_dir>` basename with leading `run_` stripped).
  The primer-cluster output directory obeys the same non-empty/`--force`
  semantics as the main output directory; with `--force`, only this stage's
  owned files/directories (`primer_clusters.tsv`, `primer_consensus.fasta`,
  `primer_cluster_qc.json`, `filtered/`, `offtarget/`, `review/`) are replaced.
- `--het-refine <BOOL>`: enable het-pair modal refinement (default `true`;
  set `false` to disable) for both flank-discovery strategies; see the section
  below.
- `--diagnostics`: optional path for a JSON Lines file with per-locus
  measurement histograms (`raw_len_counts`, per-region `counts_adj`,
  `counts_ext`, `counts_raw`, `counts`, and joint `vec_counts`).
- `INPUT...`: one or more FASTQ files or directories. Directories are scanned
  at the top level only; only ordinary `.fastq` files are used (no recursion,
  no `.gz`). Each barcode is the filename stem and must be safe/unique
  (`[A-Za-z0-9._-]`, not reserved, no case-insensitive duplicates).

## Output

`<out_dir>/calls.tsv` with one row per barcode x primer (including barcodes
with no reads):

```
sample	primer	genotype	zygosity	coordinate	n_reads	n_regions	template_len	phase_support	region_summary
```

`sample` is the barcode, `coordinate` is `ssr_region`. Rows are sorted by
`(sample, primer)`. Each called region in `region_summary` is formatted as
`R<idx>:<alleles>:<zygosity>:unit=<repeat_unit_motif>` (motif sequences, comma-separated when a region has multiple) (regions joined by `;`),
and `NO_SSR(whole)` rows are unchanged.

`<out_dir>/flanks.tsv` is always written (both flank-discovery modes) with one
row per accepted SSR flank pair, sorted by `(barcode, primer, region_id)`.
It has 37 columns:

```
barcode primer region_id left_flank right_flank support support_frac unit motif n_reads anchor_support_reads anchor_frac repeat_support_reads repeat_frac max_inter_purity cluster_support cluster_reads cluster_frac n_instances n_reliable_instances mode_detected ref_detected is_hard_candidate flank_source flank_len_l flank_len_r homology_ok homology_l homology_r locus_ms locus_me locus_lo locus_hi max_span rep_span span motif_norms
```

- `template_ssr`: 25 bp template flanks immediately outside each measured region
  (`start-25..start`, `end..end+25`), `region_id={primer}_r{idx}`, with
  `span`, `unit`, `motif`, `n_reads` populated and cluster_consensus-specific diagnostic
  columns left empty. Regions with either flank shorter than 8 bp are skipped.
- `cluster_consensus`: all 37 fields populated from per-`(barcode, primer)`
  allele-cluster consensus discovery. The profile parameters are fixed
  in-code; every amplicon is processed independently with no cross-amplicon
  state. `calls.tsv` `template_len` for `cluster_consensus` is the median read length
  (matching the Python e2e harness).

## Stage-2 read-level repeat boundary normalization

Both flank-discovery strategies keep stage 1 unchanged (`template_ssr`: template
selection, SSR hit discovery, initial region specs, flanks, anchors and the
anchor-based interval `[l, r)`; `cluster_consensus`: clustering, flank discovery,
locus merging and the anchor-based measurement interval derived from each
accepted flank pair), then apply a read-level normalization before counting.
Enabled by default (`--repeat-normalize true`; set `false` to reproduce the
stage-1 anchor counts).  It is implemented in `src/normalize.rs` and applied
in `src/measure.rs` (`template_ssr`) and `src/flank.rs` (`cluster_consensus`, using the
representative consensus region sequence for the template-purity check):

- Only regions whose motif tokens (splitting on `;` or `,`, each optionally
  `MOTIFxREPS`) reduce to a single primitive cyclic rotation class (e.g. `AG`
  or `TCx4;CTx52`) and whose template region sequence is itself a high-purity
  tandem repeat (best-rotation match fraction >= 0.98) are eligible; the
  region span must also be a multiple of the unit. Multi-class/composite
  regions and malformed tokens (including `unit == 0`) fall back to originals.
- Around the measured interval `[l, r)` (window expanded by 24 bp each side),
  maximal exact runs matching any cyclic rotation of the primitive motif are
  found; runs shorter than 2 motif units are discarded. Runs touching the
  scan-window boundary are treated as potentially truncated and discarded so
  a clipped repeat length is never emitted as a complete tract.
- Non-overlapping runs are merged across gaps <= `max_gap_bp` (default 1 bp)
  with purity >= 0.75 when both sides are at least 2 units, allowing
  single-base indel/sequencing-error phase shifts inside long repeats while
  stopping at 2+ bp interruptions/flanks. The bridged gap base is included
  in the merged span before unit flooring. Overlapping runs are never merged.
- Each merged tract is floored to complete motif units (trimming partial /
  non-motif flank bases absorbed at measurement edges such as the S09 `ACAG`
  spacer, and keeping repeat units clipped by an anchor such as the S09 long
  read's trailing `AGAG`).
- The candidate with greatest overlap with `[l, r)` is selected; if it
  overlaps < 50% of the interval, changes length by < 1 full motif unit
  (treated as anchor jitter/stutter), or changes by > 30 bp, the original
  anchor-based length is used.
- `counts_adj`, `counts` and joint `vec_counts` use the normalized length;
  `counts_raw`/`counts_ext` keep the original anchor measurements. Genotype
  and zygosity kernel/decision logic is unchanged, and multi-region genotypes
  remain the phased sum of normalized region lengths.

Limitations: composite/multi-motif regions (e.g. `CAAx3;AAGAx6`) and
low-purity template regions are intentionally left at their stage-1 values;
homopolymer-rich flanks can still act as near-repeats; borderline het/hom
decisions can flip when normalization sharpens length peaks.

## Hom-region modal fallback guard

With `--flank-discovery template_ssr`, homozygous region calls normally take the
maximum-likelihood panel-kernel allele. At the upper end of the embedded
panel (e.g. unit 2 stops at copy 25 = 50 bp), larger alleles reuse the clamped
edge kernel, which can make a lower allele win the likelihood despite the
histogram mode being higher. The guard only affects the hom branch (het
calls and het/hom thresholds are unchanged): when the ML best-hom allele
differs from the observed histogram mode over the candidate set (highest
support; ties -> higher hom LL, then smaller allele) and either

- the ML allele copy is inside panel support while the mode allele copy is
  beyond it (`edge_clamped`), or
- `(LL_ml - LL_mode) / n <= --modal-margin-per-read` (default `0.05`
  nats/read),

the called hom allele is the mode allele. Disable with `--modal-guard false`.
The guard applies to both `template_ssr` and `cluster_consensus`.

The CLI genotyping pipeline also supports two het-pair refinements for both
flank-discovery strategies, gated by `--het-refine true` (default `true`;
`GenotypeOpts` defaults remain off/legacy):

- `het_mode_guard` / `het_mode_margin_per_read` (default `0.10` nats/read):
  if a selected het allele lies one repeat unit below a higher-support allele
  (not the pair's other allele), snap it upward to the support mode and
  recompute the pair EM when `(LL_pair - LL_snapped) / n <= margin`.
- `adj_minor_longer` (`0.25` when `--het-refine true`, legacy `0.40`; with
  `dlln_adj` `0.39`): for adjacent alleles differing by exactly one repeat unit
  whose minor allele is *longer* than the major allele (cannot be PCR stutter
  of the major), relax the adjacent minor-fraction cutoff. Shorter minor
  alleles keep the stricter 0.40 cutoff.
- Broad allele cluster center refinement (`--broad-allele-center`, default
  `true`; `--broad-allele-center-min-span-units`, default `4.0`): for het calls,
  when a selected allele's length cluster spans at least the configured number
  of repeat units, replace that allele with a grid-aware cluster center and
  refit the pair EM: on-grid selected alleles use the repeat-grid cluster median
  (or the grid-snapped support-weighted mean for deeply bimodal ladders);
  off-grid selected alleles use the support-anchored observed median, snapped to
  the repeat grid only when that grid point has real read support. This centers
  wide slippage ladders (e.g. long AG repeats at the panel edge) instead of
  picking a single support-mode peak.

## Primer mismatch-cluster consensus identification and routing

`--primer-cluster-filter true` inserts a stage after `amplicut` and before
template/SSR measurement. It is on by default (set `--primer-cluster-filter
false` to disable); `calls.tsv`/`flanks.tsv` formats are unchanged either way.

- **Per-read primer metadata**: each read's F and R primer ends are re-aligned
  in the amplicut-normalized orientation. A canonical signature records the
  edit count and edit details per end (substitution/insertion/deletion,
  position in primer orientation, and the 3' five-bp window flag), e.g.
  `F:sub@21:G>T(3p);R:exact`. Filtered/off-target/review FASTQ headers carry
  `primer=`, `primer_class=`, `edit_count=`, `signature=`, and
  `edit_positions=` tags; the original read ID is preserved.
- **Clustering**: within each barcode x primer, reads are grouped by exact vs
  mismatch signature (`exact`, `m1`, `m2`, ...). `min_reads`,
  `consensus_frac`, and `signature_frac` gate cluster support.
- **Reads-level consensus**: the most frequent exact sequence (shorter then
  lexicographic tie-break) is the backbone; unique sequences are globally
  aligned with edlib CIGAR and column-majority voted (including deletions and
  boundary insertions). `consensus_reads` counts reads with global alignment
  identity >= 0.95 to the consensus.
- **SSR-aware classification**: each consensus is compared with the main
  reference (exact cluster if it passes `min_reads`, otherwise the dominant
  cluster, using up to 8 exact-cluster variant references) with SSR intervals
  (expanded by a 5 bp boundary margin) and primer zones masked. Features are
  full `identity_to_main`, `non_ssr_identity`, `non_ssr_diffs`,
  `non_primer_non_ssr_diffs`, and per-`(primer, signature)` cross-sample
  presence and ratio distribution computed independently per run (never
  merged across runs):
  - `MAIN`: exact-match cluster, retained; `NOISE`: low support / low
    consensus agreement, excluded to QC; `PARALOG_OFF_TARGET`: non-SSR
    identity <= `paralog_identity` or non-SSR diffs above allowance
    (`max(1, floor(0.01 * non_ssr_cols))`), or high cross-sample presence with
    continuous ratios without allelic segregation, or continuous ratios across
    >= 2 present loci; excluded to `offtarget/`; `CANDIDATE_ALLELE`: high
    non-SSR identity, differences confined to primer/SSR with allelic
    segregation evidence, retained in `filtered/` for normal SSR length
    genotyping (never directly called het); `REVIEW`: remaining ambiguous
    clusters, excluded to `review/` unless `review_in_genotyping=true`.
- **Outputs** (default `<out_dir>/primer_cluster/`):
  `primer_clusters.tsv` (one row per cluster with FR-1/FR-3/FR-4 fields plus
  `signature_frac`, `non_ssr_identity`, `non_primer_non_ssr_diffs`,
  `present_cluster_loci`, `max_ratio`, `allelic_band_fraction`,
  `total_locus_reads`), `primer_consensus.fasta`, `primer_cluster_qc.json`
  (parameters, read/cluster/locus counts, per-primer stats, affected loci,
  signature stats), and `filtered/`, `offtarget/`, `review/` FASTQ
  directories. With the feature enabled, SSR measurement/genotyping reads
  `<out_dir>/primer_cluster/filtered/` instead of `<out_dir>/amplicut/`.
- `calls.tsv`/`flanks.tsv` schemas are unchanged; `calls.tsv.n_reads` reflects
  the filtered reads sent to measurement. Cross-sample statistics stay within
  one run. Note: because `NOISE` reads are excluded from every locus, calls
  near the minor-allele threshold can shift even at loci with no consensus
  off-target cluster; calibrate thresholds on the target dataset before
  relying on the default-enabled setting.

## Fixed pipeline

1. **amplicut** (library, no external process): `split_multi=true`,
   `max_edits=2`, `normalize_orientation=true`, `trim_primer=false`,
   `min_read_q=20`, `min_inner_len=15`, `min_span=50`, `max_span=800`,
   `seed_len=12`, `workers=8`, `batch_size=20000`, `recursive=false`,
   `merge_by_primer=false`, `keep_unmatched=false`, progress disabled.
   Optionally followed by the primer mismatch-cluster stage above
   (`--primer-cluster-filter true`, default on).
2. **Template**: exact sequence counts; candidates with count >=
   `max(5, 0.15 * max_count)`; longest, lexicographic tie-break; most-frequent
   fallback for low depth.
3. **SSR discovery**: `template_ssr` uses the `hp_tr_finder` library (0.12.0):
   `2-3,3-3,4-3,5-3,6-3` with `dedup_nested(true)`. `cluster_consensus` uses the
   native Rust `find_ssr_hits_v09` k-mer finder, matching the Python
   `hp_tr_finder` 0.9.0 CLI behavior used to generate the reference candidates.
4. **Flank discovery**: `template_ssr` uses template-SSR region specs; `cluster_consensus`
   runs exact-length clustering (count >= 3, max 12 clusters, length band
   0.5-1.5x modal length), majority consensus per cluster, SSR hit parsing
   (min SSR length 6, hit merge gap 12, locus merge gap 12), longest-supported
   reference selection (switch from modal length only when reference is at
   least 7 bp longer; frac 0.15, min reads 5), 25 bp flank extraction from the
   reference or allele consensus (min flank 8 bp), homology check (identity
   >= 0.75), and tiered read validation (12 bp anchors, repeat purity >= 0.75).
5. **Measurement** (`rsedlib`, edlib HW locations): flank anchors 24 bp,
   pad 6 bp, min anchor 8 bp, merge gap 12 bp, min SSR length 6 bp; with
   `--repeat-normalize true` (default) each read's measured length
   is normalized to the canonical repeat tract (`src/normalize.rs`) before
   recording adjacent/extended/raw counts and joint per-read vectors across
   regions; `--repeat-normalize false` keeps the raw anchor-based counts.
6. **Kernel**: reference panel empirical deltas embedded at compile time
   (`src/panel_data.rs`, generated from the job8 reference-panel tables);
   copy interpolation sigma 2.5, tempering 0.8, floor 1e-4.
7. **Genotyping**: hom/het mixture likelihood with EM; LR >= 30, dlln >= 0.5
   (adjacent 0.4), minor fraction >= 0.15 (adjacent 0.4), minor reads >= 10;
   hom-region modal fallback guard (`modal_guard=true`,
   `modal_margin_per_read=0.05`; `edge_clamped` or margin-per-read);
   multi-region read-level phasing with posterior confidence `phase_conf=5`;
   `NO_SSR(whole)` fallback when no SSR regions are found.

All stage data stays in memory; no pickle or intermediate work files are
written.

## Code layout

| File | Responsibility |
|---|---|
| `src/model.rs` | Shared data structures |
| `src/cli.rs` | CLI parsing and argument validation |
| `src/inputs.rs` | Input expansion, FASTQ reading, primer names |
| `src/amplicut_stage.rs` | amplicut library adapter |
| `src/primer_cluster.rs` | Primer mismatch signature/consensus/classification and routing stage |
| `src/template.rs` | Deterministic template selection |
| `src/ssr.rs` | hp_tr_finder library adapter and native 0.9-compatible finder |
| `src/flank.rs` | Flank discovery (`cluster_consensus`, `template_ssr` export) and `flanks.tsv` |
| `src/measure.rs` | Region specs and anchor measurement |
| `src/panel_data.rs` | Embedded reference panel data (generated) |
| `src/kernel.rs` | Interpolated/tempered/floored panel kernel |
| `src/genotype.rs` | Region model, decision, phasing, TSV output |
| `src/pipeline.rs` | Orchestration |
| `src/main.rs` | Binary entry point |
| `examples/corn_algorithm_driver.rs` | Development-time corn parity driver (not part of the CLI) |

## Tests and fixtures

```bash
cargo test
cargo clippy --all-targets -- -D warnings
cargo fmt --check
cargo tree
```

- Unit tests live in each module and compare against golden fixtures in
  `tests/fixtures/` generated from the Python baseline by
  `scripts/gen_fixtures.py`. `tests/fixtures/flank_cases.json` holds real corn
  amplicon cases for `cluster_consensus` field-for-field parity and is generated by
  development-time `scripts/gen_flank_fixtures.py`.
- `tests/fixtures/panel/` holds copies of the source panel TSVs; the
  `panel_data` tests verify the embedded tables match them row-for-row.
- `tests/e2e_pipeline.rs` drives synthetic FASTQ/primer inputs through the real
  amplicut, hp_tr_finder and rsedlib libraries and checks `calls.tsv` and
  `flanks.tsv` in both strategies.
- `tests/primer_cluster_e2e.rs` exercises the optional primer-cluster stage on
  a synthetic fixture covering NOISE, PARALOG_OFF_TARGET, and CANDIDATE_ALLELE
  routing, filtered/off-target FASTQ counts, QC JSON, candidate retention in
  SSR genotyping, feature-off parity, and `--force` output-directory
  semantics.
- `scripts/gen_panel_data.py` regenerates `src/panel_data.rs` from the
  development-time reference-panel TSVs. `scripts/validate_corn_parity.py`
  runs the full corn job08 two-run parity check into a fresh output directory
  (not part of `cargo test`): it uses `examples/corn_algorithm_driver.rs` to
  run the production `cluster_consensus` discovery/measurement/genotyping paths on
  the same pre-cut per-locus amplicut FASTQs as the Python reference (only the
  upstream amplicut stage is bypassed so the read set is identical), then
  compares all 37 `flanks.tsv` columns field-by-field, `calls.tsv` fields
  (ignoring the pre-existing Rust `region_summary` `:unit=` suffix for
  semantic comparison), and the eval742/all920 consistency summaries against
  the Python `cluster_consensus` reference outputs. Script paths are not used at
  runtime.

All modules and direct dependencies are pure Rust (`amplicut` 0.5.0,
`hp_tr_finder` 0.12.0 without `cli`, `rsedlib` 0.2.0, `clap`, `rayon`,
`anyhow`, `log`/`env_logger`; `serde_json` and `tempfile` are test-only). No
C/C++ build scripts, external CLI, or BLAS feature is used. `cargo tree` shows
only `amplicut`'s transitive `console`/`indicatif` stack pulling the `libc`
crate for terminal handling.
