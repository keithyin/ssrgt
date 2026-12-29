//! End-to-end tests for PRD-03 `prod_catalog_v1` (`--flank-discovery`).

use std::fs;
use std::path::{Path, PathBuf};

use ssrgt::cli::{CatalogGate, CatalogMeasureMode, Cli, FlankDiscovery, PrimerMode};
use ssrgt::pipeline;

const F1: &str = "GCTAGTCATGCCAGTCAGTTAC";
const R1: &str = "CAGTACGTCAGTTGCAATGCC";
const FLANK_L: &str = "GCTTAGCGATCCGTAGTCAGCAAGGTCCTA";
const FLANK_R: &str = "CATGGTCAGCCATAGCTTGACCGTATCAGA";
const SSR1: &str = "ACACACACACAC"; // AC x6
const MID1: &str = "GTCAGCTAGGCTATCGATCG";
const SSR2: &str = "AGAGAGAGAG"; // AG x5
const MID2: &str = "TGCATGCTAGCATCGATCGA";
const SSR3: &str = "ATATATATATAT"; // AT x6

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

fn build_fixture(root: &Path) -> (PathBuf, PathBuf) {
    let primers = root.join("primers.csv");
    fs::write(
        &primers,
        format!("引物名称,正向引物5'-3',,引物名称,反向引物5'-3'\nP1F,{F1},,P1R,{R1}\n"),
    )
    .unwrap();
    let input_dir = root.join("barcodes");
    fs::create_dir_all(&input_dir).unwrap();

    let insert_a = format!("{FLANK_L}{SSR1}{MID1}{SSR2}{MID2}{SSR3}{FLANK_R}");
    // Allele B differs by one base in the right-adjacent flank of SSR3.
    let mut flank_r_b = FLANK_R.as_bytes().to_vec();
    flank_r_b[0] = if flank_r_b[0] == b'A' { b'G' } else { b'A' };
    let flank_r_b = String::from_utf8(flank_r_b).unwrap();
    let insert_b = format!("{FLANK_L}{SSR1}{MID1}{SSR2}{MID2}{SSR3}{flank_r_b}");

    let mut fq = String::new();
    let mut idx = 0usize;
    for _ in 0..25 {
        fq.push_str(&fastq_record(idx, &format!("{F1}{insert_a}{}", rc(R1))));
        idx += 1;
    }
    for _ in 0..25 {
        fq.push_str(&fastq_record(idx, &format!("{F1}{insert_b}{}", rc(R1))));
        idx += 1;
    }
    fs::write(input_dir.join("bc1.fastq"), fq).unwrap();
    (primers, input_dir)
}

fn base_cli(primers: PathBuf, out_dir: PathBuf, input_dir: PathBuf) -> Cli {
    Cli {
        primers,
        out_dir,
        force: false,
        diagnostics: None,
        reference_fasta: None,
        flank_discovery: FlankDiscovery::ClusterConsensus,
        catalog_measure_mode: CatalogMeasureMode::Tract,
        catalog_gate: CatalogGate::Shadow,
        catalog_branch_flanks: false,
        catalog_diagnostics: None,
        catalog_primer_mode: PrimerMode::Auto,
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
fn catalog_shadow_is_field_for_field_cluster_consensus() {
    let tmp = tempfile::tempdir().unwrap();
    let (primers, input_dir) = build_fixture(tmp.path());
    let base_dir = tmp.path().join("base");
    let shadow_dir = tmp.path().join("shadow");
    let base_diag = tmp.path().join("base_diag.jsonl");
    let shadow_diag = tmp.path().join("shadow_diag.jsonl");
    let cat_diag = tmp.path().join("cat_diag.jsonl");

    let mut cli = base_cli(primers.clone(), base_dir.clone(), input_dir.clone());
    cli.diagnostics = Some(base_diag.clone());
    pipeline::run(&cli).unwrap();

    let mut cli = base_cli(primers, shadow_dir.clone(), input_dir);
    cli.flank_discovery = FlankDiscovery::ProdCatalogV1;
    cli.catalog_gate = CatalogGate::Shadow;
    cli.diagnostics = Some(shadow_diag.clone());
    cli.catalog_diagnostics = Some(cat_diag.clone());
    pipeline::run(&cli).unwrap();

    assert_eq!(
        fs::read_to_string(base_dir.join("calls.tsv")).unwrap(),
        fs::read_to_string(shadow_dir.join("calls.tsv")).unwrap(),
        "shadow calls.tsv must match cluster_consensus"
    );
    assert_eq!(
        fs::read_to_string(base_dir.join("flanks.tsv")).unwrap(),
        fs::read_to_string(shadow_dir.join("flanks.tsv")).unwrap(),
        "shadow flanks.tsv must match cluster_consensus"
    );
    assert_eq!(
        fs::read_to_string(&base_diag).unwrap(),
        fs::read_to_string(&shadow_diag).unwrap(),
        "shadow evaluator diagnostics must match cluster_consensus"
    );

    let cat_text = fs::read_to_string(&cat_diag).unwrap();
    let line = cat_text.lines().next().expect("catalog diagnostics line");
    let v: serde_json::Value = serde_json::from_str(line).unwrap();
    assert_eq!(v["gate"], "shadow");
    assert_eq!(v["chosen"], "cluster_consensus");
    assert_eq!(v["primer_mode"], "trimmed");
    assert!(v["regions"].as_array().unwrap().len() >= 3);
}

#[test]
fn catalog_hybrid_selects_catalog_and_supports_branch_flanks() {
    let tmp = tempfile::tempdir().unwrap();
    let (primers, input_dir) = build_fixture(tmp.path());
    let out_dir = tmp.path().join("hybrid");
    let diag_path = tmp.path().join("eval_diag.jsonl");
    let cat_diag = tmp.path().join("cat_diag.jsonl");

    let mut cli = base_cli(primers, out_dir.clone(), input_dir);
    cli.flank_discovery = FlankDiscovery::ProdCatalogV1;
    cli.catalog_gate = CatalogGate::Hybrid;
    cli.catalog_branch_flanks = true;
    cli.diagnostics = Some(diag_path.clone());
    cli.catalog_diagnostics = Some(cat_diag.clone());
    pipeline::run(&cli).unwrap();

    let cat_text = fs::read_to_string(&cat_diag).unwrap();
    let v: serde_json::Value = serde_json::from_str(cat_text.lines().next().unwrap()).unwrap();
    assert_eq!(v["gate"], "hybrid");
    assert_eq!(v["chosen"], "catalog", "record: {v}");
    let regions = v["regions"].as_array().unwrap();
    assert!(regions.len() >= 3);
    assert!(regions.iter().any(|r| r["boundary_allele_specific"] == 1));

    // Evaluator diagnostics schema: per-call regions with motifs/unit/counts.
    let diag_text = fs::read_to_string(&diag_path).unwrap();
    let d: serde_json::Value = serde_json::from_str(diag_text.lines().next().unwrap()).unwrap();
    let dregs = d["regions"].as_array().unwrap();
    assert!(!dregs.is_empty());
    assert!(dregs[0].get("motifs").is_some());
    assert!(dregs[0].get("unit").is_some());
    assert!(dregs[0].get("counts_adj").is_some());

    // flanks.tsv stays 37-column compatible and contains branch rows.
    let flanks_text = fs::read_to_string(out_dir.join("flanks.tsv")).unwrap();
    let mut lines = flanks_text.lines();
    assert_eq!(lines.next().unwrap().split('\t').count(), 37);
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect::<Vec<_>>()).collect();
    assert!(!rows.is_empty());
    assert!(rows.iter().all(|r| r.len() == 37));
    assert!(
        rows.iter().any(|r| r[2].contains("_a")),
        "expected per-allele branch flank row, got ids {:?}",
        rows.iter().map(|r| r[2]).collect::<Vec<_>>()
    );

    let calls = fs::read_to_string(out_dir.join("calls.tsv")).unwrap();
    assert!(calls.starts_with(
        "sample\tprimer\tgenotype\tzygosity\tcoordinate\tn_reads\tn_regions\ttemplate_len\tphase_support\tregion_summary\n"
    ));
    assert!(calls.lines().nth(1).unwrap().split('\t').nth(4) == Some("ssr_region"));
}
