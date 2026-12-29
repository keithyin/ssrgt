//! End-to-end synthetic test for the primer mismatch-cluster stage.

use std::fs;
use std::path::{Path, PathBuf};

use ssrgt::cli::{Cli, FlankDiscovery};
use ssrgt::pipeline;

const F1: &str = "GCTAGTCATGCCAGTCAGTTAC";
const R1: &str = "CAGTACGTCAGTTGCAATGCC";
const FLANK_L: &str = "GCTTAGCGATCCGTAGTCAGCAAGGTCCTA";
const FLANK_R: &str = "CATGGTCAGCCATAGCTTGACCGTATCAGA";
const SSR_MAIN: &str = "ACACACACACACACAC"; // 8 x AC
const SSR_CAND: &str = "ACACACACACACACACACAC"; // 10 x AC
const PARALOG_INSERT: &str = "GGTTCAGGATCCGTTACGTAGCTAGGCTTACGATCGTTAGGCATCCGTAAGCTTGCCTAGGATCCGT";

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

fn mutate(seq: &str, idx0: usize, alt: u8) -> String {
    let mut b = seq.as_bytes().to_vec();
    assert_ne!(b[idx0], alt);
    b[idx0] = alt;
    String::from_utf8(b).unwrap()
}

fn flip_base(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

fn fq(read: &str) -> String {
    format!("@r\n{read}\n+\n{}\n", "I".repeat(read.len()))
}

fn push_reads(buf: &mut String, f: &str, r: &str, insert: &str, count: usize) {
    let read = format!("{f}{insert}{}", rc(r));
    for _ in 0..count {
        buf.push_str(&fq(&read));
    }
}

fn build_fixture(root: &Path) -> (PathBuf, PathBuf) {
    let primers = root.join("primers.tsv");
    fs::write(&primers, format!("P1\t{F1}\t{R1}\n")).unwrap();
    let input_dir = root.join("barcodes");
    fs::create_dir_all(&input_dir).unwrap();

    let main_insert = format!("{FLANK_L}{SSR_MAIN}{FLANK_R}");
    let cand_insert = format!("{FLANK_L}{SSR_CAND}{FLANK_R}");
    let cand_f = mutate(
        F1,
        11,
        if F1.as_bytes()[11] == b'A' {
            b'G'
        } else {
            b'A'
        },
    );
    // Fixed 3' mismatch off-target template.
    let par_f = mutate(
        F1,
        F1.len() - 1,
        if F1.as_bytes()[F1.len() - 1] == b'A' {
            b'G'
        } else {
            b'A'
        },
    );
    assert_ne!(cand_f, F1);
    assert_ne!(par_f, F1);

    // barcodes: bc1/bc3 have main + candidate + off-target + random noise;
    // bc2 has candidate only + noise (no exact main reads).
    let mut bc1 = String::new();
    push_reads(&mut bc1, F1, R1, &main_insert, 80);
    push_reads(&mut bc1, &cand_f, R1, &cand_insert, 80);
    push_reads(&mut bc1, &par_f, R1, PARALOG_INSERT, 20);
    for i in 0..8usize {
        let pos = i % 6 + 3; // distinct positions, each signature n=1
        let nf = mutate(F1, pos, flip_base(F1.as_bytes()[pos]));
        push_reads(&mut bc1, &nf, R1, &main_insert, 1);
    }
    fs::write(input_dir.join("bc1.fastq"), bc1).unwrap();

    let mut bc2 = String::new();
    push_reads(&mut bc2, &cand_f, R1, &cand_insert, 100);
    for i in 0..8usize {
        let pos = i % 6 + 3;
        let nf = mutate(F1, pos, flip_base(F1.as_bytes()[pos]));
        push_reads(&mut bc2, &nf, R1, &main_insert, 1);
    }
    fs::write(input_dir.join("bc2.fastq"), bc2).unwrap();

    let mut bc3 = String::new();
    push_reads(&mut bc3, F1, R1, &main_insert, 80);
    push_reads(&mut bc3, &cand_f, R1, &cand_insert, 80);
    push_reads(&mut bc3, &par_f, R1, PARALOG_INSERT, 20);
    for i in 0..8usize {
        let pos = i % 6 + 3;
        let nf = mutate(F1, pos, flip_base(F1.as_bytes()[pos]));
        push_reads(&mut bc3, &nf, R1, &main_insert, 1);
    }
    fs::write(input_dir.join("bc3.fastq"), bc3).unwrap();

    (primers, input_dir)
}

fn make_cli(primers: PathBuf, out_dir: PathBuf, input_dir: PathBuf, enabled: bool) -> Cli {
    Cli {
        primers,
        out_dir,
        force: false,
        diagnostics: None,
        reference_fasta: None,
        flank_discovery: FlankDiscovery::TemplateSsr,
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
        primer_cluster_filter: enabled,
        primer_cluster_min_reads: 10,
        primer_cluster_consensus_frac: 0.80,
        primer_cluster_signature_frac: 0.80,
        primer_cluster_paralog_identity: 0.90,
        primer_cluster_allele_identity: 0.95,
        primer_cluster_cross_sample_presence: 0.80,
        primer_cluster_output_dir: None,
        primer_cluster_review_in_genotyping: false,
        run_id: Some("synthetic_run".to_string()),
        inputs: vec![input_dir],
    }
}

fn read_fastq_count(path: &Path) -> usize {
    if !path.exists() {
        return 0;
    }
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with('@'))
        .count()
}

#[test]
fn primer_cluster_stage_routes_noise_offtarget_and_candidate() {
    let tmp = tempfile::tempdir().unwrap();
    let (primers, input_dir) = build_fixture(tmp.path());
    let out_dir = tmp.path().join("out_on");
    let cli = make_cli(primers.clone(), out_dir.clone(), input_dir.clone(), true);
    pipeline::run(&cli).unwrap();

    let pc_dir = out_dir.join("primer_cluster");
    let tsv = fs::read_to_string(pc_dir.join("primer_clusters.tsv")).unwrap();
    let header = tsv.lines().next().unwrap();
    assert!(header.starts_with("run\tsample\tprimer\tcluster_id\tclass\tn_reads"));
    assert!(header.contains("match_signature"));
    assert!(header.contains("classification"));
    assert!(
        tsv.lines().any(|l| l.contains("PARALOG_OFF_TARGET")),
        "{tsv}"
    );
    assert!(tsv.lines().any(|l| l.contains("CANDIDATE_ALLELE")), "{tsv}");
    assert!(tsv.lines().any(|l| l.contains("NOISE")), "{tsv}");
    assert!(tsv.lines().any(|l| l.contains("\tMAIN\t")), "{tsv}");

    // Off-target reads written separately and excluded from filtered FASTQ.
    let off_dir = pc_dir.join("offtarget");
    let filt_dir = pc_dir.join("filtered");
    assert_eq!(read_fastq_count(&off_dir.join("bc1__P1.fastq")), 20);
    assert_eq!(read_fastq_count(&off_dir.join("bc3__P1.fastq")), 20);
    assert!(!off_dir.join("bc2__P1.fastq").exists());
    // bc1: 80 main + 80 candidate kept; 20 off-target + 8 noise excluded.
    assert_eq!(read_fastq_count(&filt_dir.join("bc1__P1.fastq")), 160);
    // bc2: 100 candidate kept; 8 noise excluded.
    assert_eq!(read_fastq_count(&filt_dir.join("bc2__P1.fastq")), 100);

    // Consensus FASTA + QC JSON are written and parse.
    let fasta = fs::read_to_string(pc_dir.join("primer_consensus.fasta")).unwrap();
    assert!(fasta.contains(">bc1__P1__"));
    let qc_text = fs::read_to_string(pc_dir.join("primer_cluster_qc.json")).unwrap();
    let qc: serde_json::Value = serde_json::from_str(&qc_text).unwrap();
    assert_eq!(qc["run"], "synthetic_run");
    assert_eq!(qc["enabled"], true);
    assert_eq!(qc["summary"]["reads_by_classification"]["NOISE"], 24);
    assert_eq!(
        qc["summary"]["reads_by_classification"]["PARALOG_OFF_TARGET"],
        40
    );
    assert_eq!(
        qc["summary"]["reads_by_classification"]["CANDIDATE_ALLELE"],
        260
    );
    assert!(qc["summary"]["loci_with_offtarget"].as_u64().unwrap() >= 2);
    assert!(qc["summary"]["loci_with_candidate"].as_u64().unwrap() >= 3);

    // Candidate reads are kept and SSR genotyping still sees both alleles.
    let calls = fs::read_to_string(out_dir.join("calls.tsv")).unwrap();
    let row_bc1 = calls
        .lines()
        .find(|l| l.starts_with("bc1\tP1\t"))
        .expect("bc1 P1 call");
    let cols: Vec<&str> = row_bc1.split('\t').collect();
    assert_eq!(
        cols[3], "het",
        "candidate allele should remain visible: {row_bc1}"
    );
    let row_bc3 = calls.lines().find(|l| l.starts_with("bc3\tP1\t")).unwrap();
    assert!(row_bc3.contains("\thet\t"), "bc3 call: {row_bc3}");
    let row_bc2 = calls
        .lines()
        .find(|l| l.starts_with("bc2\tP1\t"))
        .expect("bc2 P1 call");
    assert!(row_bc2.contains("\thom\t"), "bc2 call: {row_bc2}");

    // Feature-off run adds no primer_cluster output and preserves calls.
    let off_out = tmp.path().join("out_off");
    let cli_off = make_cli(primers, off_out.clone(), input_dir, false);
    pipeline::run(&cli_off).unwrap();
    assert!(!off_out.join("primer_cluster").exists());
    let calls_off = fs::read_to_string(off_out.join("calls.tsv")).unwrap();
    let call_sig = |text: &str| -> Vec<String> {
        text.lines()
            .map(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                // n_reads (index 5) and phase_support (index 8) depend on the
                // filtered read subset; genotype/zygosity/coordinate,
                // template_len and region_summary must match.
                [c[0], c[1], c[2], c[3], c[4], c[7], c[9]].join("\t")
            })
            .collect()
    };
    assert_eq!(
        call_sig(&calls),
        call_sig(&calls_off),
        "feature on/off genotypes differ in synthetic fixture"
    );
}

#[test]
fn primer_cluster_output_dir_requires_force_when_nonempty() {
    let tmp = tempfile::tempdir().unwrap();
    let (primers, input_dir) = build_fixture(tmp.path());
    let out_dir = tmp.path().join("out");
    let custom = tmp.path().join("custom_pc");
    fs::create_dir_all(&custom).unwrap();
    fs::write(custom.join("existing.txt"), b"keep").unwrap();
    let mut cli = make_cli(primers, out_dir, input_dir, true);
    cli.primer_cluster_output_dir = Some(custom.clone());
    let err = pipeline::run(&cli).unwrap_err().to_string();
    assert!(
        err.contains("primer-cluster output directory is not empty"),
        "{err}"
    );

    cli.force = true;
    pipeline::run(&cli).unwrap();
    assert!(custom.join("existing.txt").exists());
    assert!(custom.join("primer_clusters.tsv").exists());
    assert!(custom.join("filtered").is_dir());
}
