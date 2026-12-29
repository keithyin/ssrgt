//! Command-line argument parsing and argument-level validation.

use std::path::PathBuf;

use anyhow::{bail, Context, Result};
use clap::{Parser, ValueEnum};

/// Flank-pair discovery strategy.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, ValueEnum)]
pub enum FlankDiscovery {
    /// Template + template-SSR discovery (legacy behavior).
    #[value(name = "template_ssr", alias = "mode")]
    TemplateSsr,
    /// Per-amplicon allele-cluster consensus flank discovery (cluster_consensus).
    #[value(name = "cluster_consensus", alias = "prod_v4t_d7")]
    ClusterConsensus,
    /// PRD-03 primer-anchored whole-amplicon allele catalog (prod_catalog_v1, default).
    #[value(name = "prod_catalog_v1")]
    #[default]
    ProdCatalogV1,
    /// Reference-anchored SSR region discovery from an external reference amplicon FASTA.
    #[value(name = "reference_anchored")]
    ReferenceAnchored,
    /// Reference-aligned SSR core measurement via read-to-reference alignment.
    #[value(name = "reference_aligned")]
    ReferenceAligned,
}

/// Measurement mode for `--flank-discovery prod_catalog_v1` (PRD-03).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, ValueEnum)]
pub enum CatalogMeasureMode {
    /// CIGAR boundary-mapped region length diff (CigarDiff).
    #[value(name = "cigar", alias = "cigar_diff")]
    Cigar,
    /// CIGAR diff followed by stage-2 canonical repeat tract normalization.
    #[value(name = "cigar_norm")]
    CigarNorm,
    /// Read-level repeat tract span overlapping the mapped window (default).
    #[value(name = "tract")]
    #[default]
    Tract,
    /// Assign each read to the nearest high-support allele template and
    /// measure with its allele-specific region coordinates (+ tract).
    #[value(name = "allele_tmpl_tract", alias = "allele_tmpl")]
    AlleleTemplateTract,
}

/// Gating mode for `--flank-discovery prod_catalog_v1` (PRD-03).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, ValueEnum)]
pub enum CatalogGate {
    /// Always use the catalog measurement/flanks.
    #[value(name = "off")]
    Off,
    /// Run-local hybrid gate: use catalog only when the amplicon meets the
    /// structural-defect condition (`n_loci >= 3 && (min LCP/LCS < 15 ||
    /// boundary_allele_specific)`), otherwise keep `cluster_consensus` (default).
    #[value(name = "hybrid")]
    #[default]
    Hybrid,
    /// Shadow mode: emit catalog diagnostics but keep `cluster_consensus`
    /// measurement/flanks.
    #[value(name = "shadow")]
    Shadow,
}

/// Primer-handling mode for `--flank-discovery prod_catalog_v1`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, ValueEnum)]
pub enum PrimerMode {
    /// Trim primer ends automatically; fall back to insert-only when reads
    /// appear to be already trimmed.
    #[value(name = "auto")]
    #[default]
    Auto,
    /// Treat input reads as already-trimmed inserts (no primer trimming).
    #[value(name = "insert_only")]
    InsertOnly,
}

/// SSR-region panel-kernel genotyping from demultiplexed barcode FASTQ files.
#[derive(Debug, Parser)]
#[command(
    name = "ssrgt",
    version,
    about = "Pure-Rust SSR-region panel-kernel genotyping pipeline"
)]
pub struct Cli {
    /// Primer table (wide or long format; parsed by amplicut).
    #[arg(short = 'p', long, value_name = "FILE")]
    pub primers: PathBuf,

    /// Output directory. Must be empty unless --force is given.
    #[arg(short = 'o', long, value_name = "DIR")]
    pub out_dir: PathBuf,

    /// Allow writing into a non-empty output directory (only owned outputs
    /// `<out_dir>/amplicut`, `<out_dir>/calls.tsv`, and `<out_dir>/flanks.tsv`
    /// are replaced).
    #[arg(long)]
    pub force: bool,

    /// Optional path for per-locus measurement diagnostics (JSON Lines).
    #[arg(long, value_name = "FILE")]
    pub diagnostics: Option<PathBuf>,

    /// SSR flank discovery strategy (default: prod_catalog_v1).
    #[arg(long, value_enum, default_value_t = FlankDiscovery::ProdCatalogV1)]
    pub flank_discovery: FlankDiscovery,

    /// Path to reference amplicon FASTA for `--flank-discovery reference_anchored`
    /// or `--flank-discovery reference_aligned`.
    #[arg(long, value_name = "FILE")]
    pub reference_fasta: Option<PathBuf>,

    /// Measurement mode for `--flank-discovery prod_catalog_v1` (default: tract).
    #[arg(long, value_enum, default_value_t = CatalogMeasureMode::Tract)]
    pub catalog_measure_mode: CatalogMeasureMode,

    /// Gating mode for `--flank-discovery prod_catalog_v1` (default: hybrid).
    #[arg(long, value_enum, default_value_t = CatalogGate::Hybrid)]
    pub catalog_gate: CatalogGate,

    /// Emit per-allele branch flank rows for boundary-allele-specific catalog
    /// loci when `--flank-discovery prod_catalog_v1` (default: false).
    #[arg(long, value_name = "BOOL", default_value_t = false, action = clap::ArgAction::Set)]
    pub catalog_branch_flanks: bool,

    /// Optional path for `prod_catalog_v1` sidecar diagnostics (JSON Lines).
    #[arg(long, value_name = "FILE")]
    pub catalog_diagnostics: Option<PathBuf>,

    /// Primer handling for `prod_catalog_v1`: auto (trim with insert-only
    /// fallback) or insert_only (default: auto).
    #[arg(long, value_enum, default_value_t = PrimerMode::Auto)]
    pub catalog_primer_mode: PrimerMode,

    /// Stage-2 read-level SSR repeat boundary normalization for anchor-based
    /// strategies (default: on; set false to disable). The alignment-projection
    /// `reference_aligned` strategy does not rewrite projected core lengths.
    #[arg(long, value_name = "BOOL", default_value_t = true, action = clap::ArgAction::Set)]
    pub repeat_normalize: bool,

    /// For reference_anchored: detect pure single-motif regions whose called
    /// allele lengths are off the region's repeat-unit grid and explain the
    /// residual with a nearby homopolymer / alternate-period tract (default:
    /// false).
    #[arg(long, value_name = "BOOL", default_value_t = false, action = clap::ArgAction::Set)]
    pub residual_explain: bool,

    /// Maximum gap (bp) between adjacent SSR hits to merge them into one
    /// composite region during flank discovery and region-spec building
    /// (default: 12).
    #[arg(long, value_name = "USIZE", default_value_t = crate::flank::HIT_MERGE_GAP)]
    pub hit_merge_gap: usize,

    /// For `reference_aligned` only: emit each resolved SSR hit as an
    /// independent region even when hits touch or overlap, instead of merging
    /// them into one compound region (default: false).
    #[arg(long, value_name = "BOOL", default_value_t = false, action = clap::ArgAction::Set)]
    pub split_ssr_regions: bool,

    /// For `reference_aligned` with `--split-ssr-regions true`: decompose each
    /// SSR hit group into a canonical non-overlapping pure-motif tiling
    /// instead of emitting overlapping hit intervals (default: false).
    #[arg(long, value_name = "BOOL", default_value_t = false, action = clap::ArgAction::Set)]
    pub disjoint_ssr_regions: bool,

    /// Hom-region modal fallback guard for `--flank-discovery template_ssr` (default:
    /// on; set false to disable). When the ML best-hom allele differs from the
    /// observed histogram mode and either the mode allele lies beyond panel
    /// copy support while the ML allele is in-range, or the per-read ML
    /// log-likelihood margin is at most `--modal-margin-per-read`, call the
    /// mode allele instead. Het calls are unchanged; ignored by cluster_consensus.
    #[arg(long, value_name = "BOOL", default_value_t = true, action = clap::ArgAction::Set)]
    pub modal_guard: bool,

    /// Per-read ML log-likelihood margin threshold for the modal fallback
    /// guard (nats/read, default: 0.05).
    #[arg(long, value_name = "F64", default_value_t = 0.05)]
    pub modal_margin_per_read: f64,

    /// Enable het-pair modal refinement (default: on). Applies to both
    /// flank-discovery strategies: snap selected het alleles upward to a
    /// higher-support allele within one repeat unit when the per-read
    /// log-likelihood loss is <= 0.10, relax the adjacent minor-fraction
    /// threshold to 0.25 when the minor allele is longer than the major
    /// allele, and set the adjacent dlln threshold to 0.39.
    #[arg(long, value_name = "BOOL", default_value_t = true, action = clap::ArgAction::Set)]
    pub het_refine: bool,

    /// Center broad multi-peak het allele clusters on a grid-aware cluster
    /// center (default: on). On-grid alleles use the repeat-grid cluster
    /// median (grid-snapped mean for deeply bimodal ladders); off-grid alleles
    /// use the support-anchored observed median, snapped to the repeat grid
    /// when supported. Replaces single-peak point estimates for wide slippage
    /// ladders; disable for legacy behaviour.
    #[arg(long, value_name = "BOOL", default_value_t = true, action = clap::ArgAction::Set)]
    pub broad_allele_center: bool,

    /// Minimum cluster span in repeat units for broad-allele center
    /// refinement (default: 4.0).
    #[arg(long, value_name = "F64", default_value_t = 4.0)]
    pub broad_allele_center_min_span_units: f64,

    /// Enable primer mismatch-cluster consensus identification and
    /// paralog/off-target routing between amplicut and SSR measurement
    /// (default: on).
    #[arg(long, value_name = "BOOL", default_value_t = true, action = clap::ArgAction::Set)]
    pub primer_cluster_filter: bool,

    /// Minimum reads for a mismatch cluster to form a consensus.
    #[arg(long, value_name = "USIZE", default_value_t = 10)]
    pub primer_cluster_min_reads: usize,

    /// Minimum dominant-consensus read fraction for a mismatch cluster.
    #[arg(long, value_name = "F64", default_value_t = 0.80)]
    pub primer_cluster_consensus_frac: f64,

    /// Minimum same-signature read fraction for a mismatch cluster.
    #[arg(long, value_name = "F64", default_value_t = 0.80)]
    pub primer_cluster_signature_frac: f64,

    /// Non-SSR identity threshold for paralog/off-target divergence.
    #[arg(long, value_name = "F64", default_value_t = 0.90)]
    pub primer_cluster_paralog_identity: f64,

    /// Non-SSR identity threshold for candidate homologous alleles.
    #[arg(long, value_name = "F64", default_value_t = 0.95)]
    pub primer_cluster_allele_identity: f64,

    /// Cross-sample presence threshold for paralog/off-target routing.
    #[arg(long, value_name = "F64", default_value_t = 0.80)]
    pub primer_cluster_cross_sample_presence: f64,

    /// Output directory for primer-cluster tables, consensus FASTA, filtered
    /// and off-target FASTQs and QC JSON (default: `<out_dir>/primer_cluster`).
    #[arg(long, value_name = "DIR")]
    pub primer_cluster_output_dir: Option<PathBuf>,

    /// Keep REVIEW/UNKNOWN mismatch clusters in main locus SSR genotyping
    /// (default: false, excluded to the review list).
    #[arg(long, value_name = "BOOL", default_value_t = false, action = clap::ArgAction::Set)]
    pub primer_cluster_review_in_genotyping: bool,

    /// Run label written to primer-cluster outputs (default: derived from
    /// `<out_dir>` basename with a leading `run_` stripped).
    #[arg(long, value_name = "ID")]
    pub run_id: Option<String>,

    /// Barcode FASTQ file(s) and/or directories (top level `.fastq` only).
    #[arg(required = true, value_name = "INPUT")]
    pub inputs: Vec<PathBuf>,
}

/// Parses CLI arguments via clap.
pub fn parse_args() -> Cli {
    Cli::parse()
}

impl Cli {
    /// Argument-level validation only; does not read FASTQ or primer contents.
    pub fn validate(&self) -> Result<()> {
        if self.out_dir.exists() {
            if !self.out_dir.is_dir() {
                bail!(
                    "output path exists and is not a directory: {}",
                    self.out_dir.display()
                );
            }
            let mut entries = std::fs::read_dir(&self.out_dir).with_context(|| {
                format!("cannot read output directory {}", self.out_dir.display())
            })?;
            if entries.next().is_some() && !self.force {
                bail!(
                    "output directory is not empty: {} (use --force to overwrite)",
                    self.out_dir.display()
                );
            }
        }
        if !self.modal_margin_per_read.is_finite() || self.modal_margin_per_read < 0.0 {
            bail!(
                "invalid --modal-margin-per-read: {} (must be finite and >= 0)",
                self.modal_margin_per_read
            );
        }
        if !self.broad_allele_center_min_span_units.is_finite()
            || self.broad_allele_center_min_span_units <= 0.0
        {
            bail!(
                "invalid --broad-allele-center-min-span-units: {} (must be finite and > 0)",
                self.broad_allele_center_min_span_units
            );
        }
        if self.primer_cluster_min_reads == 0 {
            bail!("invalid --primer-cluster-min-reads: 0 (must be >= 1)");
        }
        let reference_mode = matches!(
            self.flank_discovery,
            FlankDiscovery::ReferenceAnchored | FlankDiscovery::ReferenceAligned
        );
        if reference_mode && self.reference_fasta.is_none() {
            match self.flank_discovery {
                FlankDiscovery::ReferenceAnchored => {
                    bail!("reference_anchored requires --reference-fasta")
                }
                FlankDiscovery::ReferenceAligned => {
                    bail!("reference_aligned requires --reference-fasta")
                }
                _ => unreachable!("reference_mode only matches reference strategies"),
            }
        }
        if self.reference_fasta.is_some() && !reference_mode {
            bail!(
                "--reference-fasta is only valid with --flank-discovery reference_anchored or reference_aligned"
            );
        }
        if self.split_ssr_regions && self.flank_discovery != FlankDiscovery::ReferenceAligned {
            bail!("--split-ssr-regions is only valid with --flank-discovery reference_aligned");
        }
        if self.disjoint_ssr_regions && self.flank_discovery != FlankDiscovery::ReferenceAligned {
            bail!("--disjoint-ssr-regions is only valid with --flank-discovery reference_aligned");
        }
        if self.disjoint_ssr_regions && !self.split_ssr_regions {
            bail!("--disjoint-ssr-regions requires --split-ssr-regions true");
        }
        for (name, value) in [
            (
                "--primer-cluster-consensus-frac",
                self.primer_cluster_consensus_frac,
            ),
            (
                "--primer-cluster-signature-frac",
                self.primer_cluster_signature_frac,
            ),
            (
                "--primer-cluster-paralog-identity",
                self.primer_cluster_paralog_identity,
            ),
            (
                "--primer-cluster-allele-identity",
                self.primer_cluster_allele_identity,
            ),
            (
                "--primer-cluster-cross-sample-presence",
                self.primer_cluster_cross_sample_presence,
            ),
        ] {
            if !value.is_finite() || !(0.0..=1.0).contains(&value) {
                bail!("invalid {name}: {value} (must be finite and in [0, 1])");
            }
        }
        Ok(())
    }

    /// Builds primer-cluster stage parameters from CLI flags.
    pub fn primer_cluster_params(&self) -> crate::primer_cluster::PrimerClusterParams {
        crate::primer_cluster::PrimerClusterParams {
            min_reads: self.primer_cluster_min_reads,
            consensus_frac: self.primer_cluster_consensus_frac,
            signature_frac: self.primer_cluster_signature_frac,
            paralog_identity: self.primer_cluster_paralog_identity,
            allele_identity: self.primer_cluster_allele_identity,
            cross_sample_presence: self.primer_cluster_cross_sample_presence,
            review_in_genotyping: self.primer_cluster_review_in_genotyping,
        }
    }

    /// Resolves the primer-cluster output directory (`<out_dir>/primer_cluster`
    /// by default).
    pub fn resolved_primer_cluster_output_dir(&self) -> PathBuf {
        self.primer_cluster_output_dir
            .clone()
            .unwrap_or_else(|| self.out_dir.join("primer_cluster"))
    }

    /// Run label for primer-cluster outputs.
    pub fn resolved_run_id(&self) -> String {
        if let Some(id) = &self.run_id {
            return id.clone();
        }
        self.out_dir
            .file_name()
            .and_then(|s| s.to_str())
            .map(|name| name.strip_prefix("run_").unwrap_or(name).to_string())
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| "run".to_string())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeat_normalize_defaults_on_and_can_be_disabled() {
        let on =
            Cli::try_parse_from(["ssrgt", "-p", "primers.csv", "-o", "out", "in.fastq"]).unwrap();
        assert!(on.repeat_normalize);
        let off = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--repeat-normalize",
            "false",
            "in.fastq",
        ])
        .unwrap();
        assert!(!off.repeat_normalize);
    }

    #[test]
    fn primer_cluster_defaults_on_and_flags_configurable() {
        let def =
            Cli::try_parse_from(["ssrgt", "-p", "primers.csv", "-o", "out", "in.fastq"]).unwrap();
        assert!(def.primer_cluster_filter);
        assert_eq!(def.primer_cluster_min_reads, 10);
        assert_eq!(def.primer_cluster_consensus_frac, 0.80);
        assert_eq!(def.primer_cluster_signature_frac, 0.80);
        assert_eq!(def.primer_cluster_paralog_identity, 0.90);
        assert_eq!(def.primer_cluster_allele_identity, 0.95);
        assert_eq!(def.primer_cluster_cross_sample_presence, 0.80);
        assert!(def.primer_cluster_output_dir.is_none());
        assert!(!def.primer_cluster_review_in_genotyping);
        assert!(def.validate().is_ok());
        assert_eq!(
            def.resolved_primer_cluster_output_dir(),
            PathBuf::from("out/primer_cluster")
        );
        let disabled = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--primer-cluster-filter",
            "false",
            "in.fastq",
        ])
        .unwrap();
        assert!(!disabled.primer_cluster_filter);
        assert_eq!(def.resolved_run_id(), "out");

        let custom = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--primer-cluster-filter",
            "true",
            "--primer-cluster-min-reads",
            "5",
            "--primer-cluster-consensus-frac",
            "0.7",
            "--primer-cluster-signature-frac",
            "0.75",
            "--primer-cluster-paralog-identity",
            "0.85",
            "--primer-cluster-allele-identity",
            "0.97",
            "--primer-cluster-cross-sample-presence",
            "0.6",
            "--primer-cluster-output-dir",
            "pc_out",
            "--primer-cluster-review-in-genotyping",
            "true",
            "--run-id",
            "run42",
            "in.fastq",
        ])
        .unwrap();
        assert!(custom.primer_cluster_filter);
        assert!(custom.validate().is_ok());
        let p = custom.primer_cluster_params();
        assert_eq!(p.min_reads, 5);
        assert_eq!(p.consensus_frac, 0.7);
        assert_eq!(p.signature_frac, 0.75);
        assert_eq!(p.paralog_identity, 0.85);
        assert_eq!(p.allele_identity, 0.97);
        assert_eq!(p.cross_sample_presence, 0.6);
        assert!(p.review_in_genotyping);
        assert_eq!(
            custom.resolved_primer_cluster_output_dir(),
            PathBuf::from("pc_out")
        );
        assert_eq!(custom.resolved_run_id(), "run42");

        let bad = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--primer-cluster-consensus-frac",
            "1.5",
            "in.fastq",
        ])
        .unwrap();
        assert!(bad.validate().is_err());
        let bad_min = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--primer-cluster-min-reads",
            "0",
            "in.fastq",
        ])
        .unwrap();
        assert!(bad_min.validate().is_err());
    }

    #[test]
    fn hit_merge_gap_defaults_to_12_and_is_configurable() {
        let def =
            Cli::try_parse_from(["ssrgt", "-p", "primers.csv", "-o", "out", "in.fastq"]).unwrap();
        assert_eq!(def.hit_merge_gap, 12);
        assert!(def.validate().is_ok());

        let custom = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--hit-merge-gap",
            "5",
            "in.fastq",
        ])
        .unwrap();
        assert_eq!(custom.hit_merge_gap, 5);
        assert!(custom.validate().is_ok());

        let zero = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--hit-merge-gap",
            "0",
            "in.fastq",
        ])
        .unwrap();
        assert_eq!(zero.hit_merge_gap, 0);
        assert!(zero.validate().is_ok());
    }

    #[test]
    fn modal_guard_defaults_on_and_can_be_configured() {
        let on =
            Cli::try_parse_from(["ssrgt", "-p", "primers.csv", "-o", "out", "in.fastq"]).unwrap();
        assert!(on.modal_guard);
        assert!(on.het_refine);
        assert_eq!(on.modal_margin_per_read, 0.05);
        assert!(on.validate().is_ok());

        let refine = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--het-refine",
            "false",
            "in.fastq",
        ])
        .unwrap();
        assert!(!refine.het_refine);
        assert!(refine.validate().is_ok());

        let custom = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--modal-guard",
            "false",
            "--modal-margin-per-read",
            "0.03",
            "in.fastq",
        ])
        .unwrap();
        assert!(!custom.modal_guard);
        assert_eq!(custom.modal_margin_per_read, 0.03);

        let bad = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--modal-margin-per-read",
            "NaN",
            "in.fastq",
        ])
        .unwrap();
        assert!(bad.validate().is_err());
    }

    #[test]
    fn reference_anchored_requires_reference_fasta() {
        let missing = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--flank-discovery",
            "reference_anchored",
            "in.fastq",
        ])
        .unwrap();
        assert_eq!(missing.flank_discovery, FlankDiscovery::ReferenceAnchored);
        assert!(missing.reference_fasta.is_none());
        assert!(missing.validate().is_err());
    }

    #[test]
    fn reference_fasta_only_valid_with_reference_anchored() {
        for strategy in ["template_ssr", "cluster_consensus", "prod_catalog_v1"] {
            let bad = Cli::try_parse_from([
                "ssrgt",
                "-p",
                "primers.csv",
                "-o",
                "out",
                "--flank-discovery",
                strategy,
                "--reference-fasta",
                "ref.fasta",
                "in.fastq",
            ])
            .unwrap();
            assert!(bad.reference_fasta.is_some());
            assert!(
                bad.validate().is_err(),
                "--reference-fasta with {strategy} should fail"
            );
        }
    }

    #[test]
    fn reference_anchored_with_fasta_passes_validation() {
        let ok = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--flank-discovery",
            "reference_anchored",
            "--reference-fasta",
            "ref.fasta",
            "in.fastq",
        ])
        .unwrap();
        assert_eq!(ok.flank_discovery, FlankDiscovery::ReferenceAnchored);
        assert_eq!(ok.reference_fasta, Some(PathBuf::from("ref.fasta")));
        assert!(ok.validate().is_ok());
    }

    #[test]
    fn reference_aligned_parses_and_requires_reference_fasta() {
        let missing = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--flank-discovery",
            "reference_aligned",
            "in.fastq",
        ])
        .unwrap();
        assert_eq!(missing.flank_discovery, FlankDiscovery::ReferenceAligned);
        assert!(missing.reference_fasta.is_none());
        let err = missing.validate().unwrap_err().to_string();
        assert!(err.contains("reference_aligned requires --reference-fasta"));
    }

    #[test]
    fn reference_aligned_with_fasta_passes_validation() {
        let ok = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--flank-discovery",
            "reference_aligned",
            "--reference-fasta",
            "ref.fasta",
            "in.fastq",
        ])
        .unwrap();
        assert_eq!(ok.flank_discovery, FlankDiscovery::ReferenceAligned);
        assert_eq!(ok.reference_fasta, Some(PathBuf::from("ref.fasta")));
        assert!(ok.validate().is_ok());
    }

    #[test]
    fn split_ssr_regions_flag_defaults_off_and_requires_reference_aligned() {
        let def = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--flank-discovery",
            "reference_aligned",
            "--reference-fasta",
            "ref.fasta",
            "in.fastq",
        ])
        .unwrap();
        assert!(!def.split_ssr_regions);
        assert!(def.validate().is_ok());

        let on = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--flank-discovery",
            "reference_aligned",
            "--reference-fasta",
            "ref.fasta",
            "--split-ssr-regions",
            "true",
            "in.fastq",
        ])
        .unwrap();
        assert!(on.split_ssr_regions);
        assert!(on.validate().is_ok());

        let wrong = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--flank-discovery",
            "template_ssr",
            "--split-ssr-regions",
            "true",
            "in.fastq",
        ])
        .unwrap();
        let err = wrong.validate().unwrap_err().to_string();
        assert!(
            err.contains(
                "--split-ssr-regions is only valid with --flank-discovery reference_aligned"
            ),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn disjoint_ssr_regions_flag_requires_split_and_reference_aligned() {
        let def = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--flank-discovery",
            "reference_aligned",
            "--reference-fasta",
            "ref.fasta",
            "--split-ssr-regions",
            "true",
            "--disjoint-ssr-regions",
            "true",
            "in.fastq",
        ])
        .unwrap();
        assert!(def.disjoint_ssr_regions);
        assert!(def.validate().is_ok());

        let no_split = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--flank-discovery",
            "reference_aligned",
            "--reference-fasta",
            "ref.fasta",
            "--disjoint-ssr-regions",
            "true",
            "in.fastq",
        ])
        .unwrap();
        let err = no_split.validate().unwrap_err().to_string();
        assert!(
            err.contains("--disjoint-ssr-regions requires --split-ssr-regions true"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn catalog_flags_default_and_parse() {
        let def =
            Cli::try_parse_from(["ssrgt", "-p", "primers.csv", "-o", "out", "in.fastq"]).unwrap();
        assert_eq!(def.flank_discovery, FlankDiscovery::ProdCatalogV1);
        assert_eq!(def.catalog_measure_mode, CatalogMeasureMode::Tract);
        assert_eq!(def.catalog_gate, CatalogGate::Hybrid);
        assert!(def.het_refine);
        assert!(def.primer_cluster_filter);
        assert!(!def.catalog_branch_flanks);
        assert!(def.catalog_diagnostics.is_none());
        assert_eq!(def.catalog_primer_mode, PrimerMode::Auto);

        let custom = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--flank-discovery",
            "prod_catalog_v1",
            "--catalog-measure-mode",
            "allele_tmpl_tract",
            "--catalog-gate",
            "hybrid",
            "--catalog-branch-flanks",
            "true",
            "--catalog-diagnostics",
            "cat.jsonl",
            "--catalog-primer-mode",
            "insert_only",
            "in.fastq",
        ])
        .unwrap();
        assert_eq!(custom.flank_discovery, FlankDiscovery::ProdCatalogV1);
        assert_eq!(
            custom.catalog_measure_mode,
            CatalogMeasureMode::AlleleTemplateTract
        );
        assert_eq!(custom.catalog_gate, CatalogGate::Hybrid);
        assert!(custom.catalog_branch_flanks);
        assert_eq!(
            custom.catalog_diagnostics.as_deref(),
            Some(std::path::Path::new("cat.jsonl"))
        );
        assert_eq!(custom.catalog_primer_mode, PrimerMode::InsertOnly);
        assert!(custom.validate().is_ok());

        // Aliases accepted for backward-compatible naming.
        let alias = Cli::try_parse_from([
            "ssrgt",
            "-p",
            "primers.csv",
            "-o",
            "out",
            "--catalog-measure-mode",
            "cigar_diff",
            "--catalog-gate",
            "off",
            "in.fastq",
        ])
        .unwrap();
        assert_eq!(alias.catalog_measure_mode, CatalogMeasureMode::Cigar);
        assert_eq!(alias.catalog_gate, CatalogGate::Off);
    }
}
