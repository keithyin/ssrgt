//! End-to-end tests for the `reference_anchored` flank discovery strategy
//! (`--flank-discovery reference_anchored --reference-fasta <FILE>`).
//!
//! The fixture builds a tiny synthetic locus:
//! - a 3-column canonical primer table (`name,forward,reverse`),
//! - a reference FASTA whose header's first token is the internal primer name
//!   (`PM01`), whose sequence contains one `GAAA` SSR (unit 4, >= 2 copies)
//!   with >= 25 bp of unique sequence on both sides,
//! - a synthetic FASTQ whose reads are the reference sequence with the SSR
//!   expanded by whole repeat units, so the measured region length is
//!   deterministic.
//!
//! The reference sequence deliberately does NOT contain the primer sequences
//! (amplicut keeps primers in the output reads, `trim_primer: false`), so the
//! measurement exercises anchor alignment against an insert-only reference.

use std::fs;
use std::path::{Path, PathBuf};

use ssrgt::cli::{Cli, FlankDiscovery};
use ssrgt::pipeline;

const F1: &str = "GCTAGTCATGCCAGTCAGTTAC";
const R1: &str = "CAGTACGTCAGTTGCAATGCC";
const F2: &str = "CCATGTCAGCTAGTCAGTTGCA";
const R2: &str = "GTCAGCCATAGCTTGACCGTA";

/// 28 bp of unique left flank (verified to produce no spurious v09 SSR hits
/// together with the rest of the reference sequence).
const LEFT: &str = "TCCTTAGCGATTACAGCTTGGCATAGCC";
/// 20 bp insert between the SSR and the right flank (no `ATGC`/`GAAA` runs,
/// so the SSR region stays a single clean `GAAAx3` hit).
const MID: &str = "TTAGCTTGACCGTAAGCTTAAGC";
/// 24 bp of unique right flank.
const RIGHT: &str = "GGTATCAGCTTGACCGTAAGCTTACGC";
/// Reference SSR tract: GAAA x3 (unit 4, 12 bp).
const SSR3: &str = "GAAAGAAAGAAA";
/// Expanded allele: GAAA x4 (16 bp).
const SSR4: &str = "GAAAGAAAGAAAGAAA";
/// PM02 reference: a second locus record without any SSR (the pipeline
/// requires a reference record for every primer in the table).
const PM02_REF: &str = "GCTAGCTTACGGATTACAGCTTAGCGGCCATTGCAAGCTGATCGGCTA";

fn rc(seq: &str) -> String {
    seq.chars()
        .rev()
        .map(|b| match b {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            other => other,
        })
        .collect()
}

fn fastq_record(idx: usize, seq: &str) -> String {
    format!("@r{idx}\n{seq}\n+\n{}\n", "I".repeat(seq.len()))
}

fn write_reads(
    f: &mut String,
    primer_f: &str,
    primer_r: &str,
    insert: &str,
    count: usize,
    start: usize,
) {
    let read = format!("{primer_f}{insert}{}", rc(primer_r));
    for i in 0..count {
        f.push_str(&fastq_record(start + i, &read));
    }
}

/// Builds primer table + reference FASTA + barcode FASTQ and returns
/// `(primers_csv, reference_fasta, input_dir)`.
fn build_fixture(root: &Path) -> (PathBuf, PathBuf, PathBuf) {
    let primers = root.join("primers.csv");
    fs::write(&primers, format!("PM01,{F1},{R1}\nPM02,{F2},{R2}\n")).unwrap();

    let reference = root.join("reference.fasta");
    fs::write(
        &reference,
        format!(
            ">PM01 amplicon insert\n{LEFT}{SSR3}{MID}{RIGHT}\n>PM02 amplicon insert\n{PM02_REF}\n"
        ),
    )
    .unwrap();

    let input_dir = root.join("barcodes");
    fs::create_dir_all(&input_dir).unwrap();

    // bc1 x PM01: two alleles, SSR GAAA x3 (20 reads) and x4 (16 reads);
    // reads are the reference sequence with the tract expanded by one whole
    // repeat unit. Both alleles stay within amplicut's span window
    // (min_span=50, max_span=800) with primers kept (trim_primer=false).
    let insert_ref = format!("{LEFT}{SSR3}{MID}{RIGHT}");
    let insert_exp = format!("{LEFT}{SSR4}{MID}{RIGHT}");
    let mut bc1 = String::new();
    write_reads(&mut bc1, F1, R1, &insert_ref, 20, 0);
    write_reads(&mut bc1, F1, R1, &insert_exp, 16, 100);
    // bc1 x PM02: no amplicon reads (no primer hits) -> no_call locus.
    fs::write(input_dir.join("bc1.fastq"), bc1).unwrap();

    // bc2: reads that match no primer -> no_call loci.
    let mut bc2 = String::new();
    for i in 0..5 {
        bc2.push_str(&fastq_record(
            i,
            "TTTTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGG",
        ));
    }
    fs::write(input_dir.join("bc2.fastq"), bc2).unwrap();

    (primers, reference, input_dir)
}

fn read_calls(path: &Path) -> Vec<Vec<String>> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    assert_eq!(
        lines.next().unwrap(),
        "sample\tprimer\tgenotype\tzygosity\tcoordinate\tn_reads\tn_regions\ttemplate_len\tphase_support\tregion_summary"
    );
    lines
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect()
}

fn read_flanks(path: &Path) -> Vec<Vec<String>> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let header = lines.next().unwrap();
    assert_eq!(header.split('\t').count(), 37, "flanks header");
    lines
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect()
}

fn base_cli(primers: PathBuf, out_dir: PathBuf, input_dir: PathBuf) -> Cli {
    Cli {
        primers,
        out_dir,
        force: false,
        diagnostics: None,
        reference_fasta: None,
        flank_discovery: FlankDiscovery::ReferenceAnchored,
        catalog_measure_mode: ssrgt::cli::CatalogMeasureMode::Tract,
        catalog_gate: ssrgt::cli::CatalogGate::Shadow,
        catalog_branch_flanks: false,
        catalog_diagnostics: None,
        catalog_primer_mode: ssrgt::cli::PrimerMode::Auto,
        repeat_normalize: true,
        residual_explain: false,
        split_ssr_regions: false,
        disjoint_ssr_regions: false,
        hit_merge_gap: 12,
        modal_guard: true,
        modal_margin_per_read: 0.05,
        het_refine: false,
        broad_allele_center: false,
        broad_allele_center_min_span_units: 4.0,
        primer_cluster_filter: false,
        primer_cluster_min_reads: 10,
        primer_cluster_consensus_frac: 0.80,
        primer_cluster_signature_frac: 0.80,
        primer_cluster_paralog_identity: 0.90,
        primer_cluster_allele_identity: 0.95,
        primer_cluster_cross_sample_presence: 0.80,
        primer_cluster_output_dir: None,
        primer_cluster_review_in_genotyping: false,
        run_id: None,
        inputs: vec![input_dir],
    }
}

#[test]
fn reference_anchored_end_to_end() {
    let tmp = tempfile::tempdir().unwrap();
    let (primers, reference, input_dir) = build_fixture(tmp.path());
    let out_dir = tmp.path().join("out");

    let mut cli = base_cli(primers.clone(), out_dir.clone(), input_dir.clone());
    cli.reference_fasta = Some(reference.clone());
    pipeline::run(&cli).unwrap();

    // calls.tsv: one row per barcode x primer, sorted by (sample, primer).
    let rows = read_calls(&out_dir.join("calls.tsv"));
    assert_eq!(rows.len(), 4, "expected 2 barcodes x 2 primers");
    let keys: Vec<(&str, &str)> = rows
        .iter()
        .map(|r| (r[0].as_str(), r[1].as_str()))
        .collect();
    assert_eq!(
        keys,
        vec![
            ("bc1", "PM01"),
            ("bc1", "PM02"),
            ("bc2", "PM01"),
            ("bc2", "PM02")
        ]
    );

    // bc1 x PM01: real reference-anchored SSR measurement.
    let r = &rows[0];
    assert_ne!(r[2], ".");
    assert_eq!(r[4], "ssr_region");
    assert_eq!(r[5], "36", "n_reads: {:?}", r);
    assert!(r[6].parse::<usize>().unwrap() >= 1);
    assert_eq!(r[7], "90", "template_len: {:?}", r);
    assert!(r[9].contains("unit=GAAA"), "summary: {}", r[9]);
    // Deterministic genotype: reads carry GAAA x3 (20 reads) and x4 (16
    // reads), so the measured tract lengths are exactly 12 and 16 bp.
    assert_eq!(r[2], "12/16", "genotype: {:?}", r);
    assert_eq!(r[3], "het", "zygosity: {:?}", r);

    // bc1 x PM02 and bc2 loci: no amplicon reads -> no_call.
    for r in &rows[1..] {
        assert_eq!(r[2], ".", "row: {:?}", r);
        assert_eq!(r[3], "no_call", "row: {:?}", r);
        assert_eq!(r[5], "0");
        assert_eq!(r[9], "NO_SSR(whole):.");
    }

    // flanks.tsv: rows for the reference-anchored PM01 region.
    let flanks = read_flanks(&out_dir.join("flanks.tsv"));
    assert!(!flanks.is_empty());
    assert!(flanks.iter().all(|row| row.len() == 37));
    let pm01: Vec<&Vec<String>> = flanks
        .iter()
        .filter(|row| row[0] == "bc1" && row[1] == "PM01")
        .collect();
    assert!(!pm01.is_empty(), "expected bc1 PM01 flank rows");
    for row in &pm01 {
        // Column indices per the 37-column flanks.tsv header:
        // 0 barcode, 1 primer, 2 region_id, 3 left_flank, 4 right_flank,
        // 7 unit, 8 motif, 9 n_reads, 23 flank_source, 35 span.
        assert_eq!(row[2], "PM01_l0", "region_id: {:?}", row[2]);
        assert_eq!(row[23], "reference", "flank_source: {:?}", row[23]);
        let left = row[3].as_str();
        let right = row[4].as_str();
        assert!(left.len() >= 8 && right.len() >= 8, "flank too short");
        assert!(left.len() <= 25 && right.len() <= 25, "flank too long");
        // Flanks must match the reference sequence around the SSR region:
        // the left flank is the reference suffix immediately before the SSR
        // and the right flank is the reference prefix immediately after it
        // (the reference after the SSR is MID + RIGHT).
        assert!(
            LEFT.ends_with(left),
            "left flank {left:?} must be the reference suffix before the SSR"
        );
        let after_ssr = format!("{MID}{RIGHT}");
        assert!(
            after_ssr.starts_with(right),
            "right flank {right:?} must be the reference prefix after the SSR"
        );
        // unit/motif/span columns reflect the reference region spec.
        assert_eq!(row[7], "4", "unit: {:?}", row[7]);
        assert_eq!(row[8], "GAAAx3", "motif: {:?}", row[8]);
        assert_eq!(row[35], "12", "span: {:?}", row[35]);
        assert_eq!(row[9], "36", "n_reads: {:?}", row[9]);
    }
}

#[test]
fn missing_reference_for_primer_is_error() {
    let tmp = tempfile::tempdir().unwrap();
    let (primers, _reference, input_dir) = build_fixture(tmp.path());

    // Reference FASTA with only a PM01 record: the PM02 locus lookup must fail.
    let ref_no_pm02 = tmp.path().join("reference_no_pm02.fasta");
    fs::write(
        &ref_no_pm02,
        format!(">PM01 amplicon insert\n{LEFT}{SSR3}{MID}{RIGHT}\n"),
    )
    .unwrap();

    let mut cli = base_cli(primers, tmp.path().join("out_missing_ref"), input_dir);
    cli.reference_fasta = Some(ref_no_pm02);
    let err = pipeline::run(&cli).unwrap_err().to_string();
    assert!(err.contains("PM02"), "error should name the primer: {err}");
    assert!(
        err.contains("no reference sequence found"),
        "error should mention the missing reference: {err}"
    );
}

#[test]
fn reference_anchored_without_reference_fasta_is_error() {
    let tmp = tempfile::tempdir().unwrap();
    let (primers, _reference, input_dir) = build_fixture(tmp.path());
    let out_dir = tmp.path().join("out_no_fasta");

    let mut cli = base_cli(primers, out_dir, input_dir);
    cli.reference_fasta = None;
    let err = pipeline::run(&cli).unwrap_err().to_string();
    assert!(
        err.contains("reference_anchored requires --reference-fasta"),
        "unexpected error: {err}"
    );
}

#[test]
fn reference_fasta_with_other_strategy_is_error() {
    let tmp = tempfile::tempdir().unwrap();
    let (primers, reference, input_dir) = build_fixture(tmp.path());
    let out_dir = tmp.path().join("out_wrong_strategy");

    let mut cli = base_cli(primers, out_dir, input_dir);
    cli.reference_fasta = Some(reference);
    cli.flank_discovery = FlankDiscovery::TemplateSsr;
    let err = pipeline::run(&cli).unwrap_err().to_string();
    assert!(
        err.contains("--reference-fasta is only valid with --flank-discovery reference_anchored"),
        "unexpected error: {err}"
    );
}
