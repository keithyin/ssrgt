//! End-to-end tracer-bullet tests for the `reference_aligned` region
//! splitting switch (`--split-ssr-regions`).

use std::fs;
use std::path::{Path, PathBuf};

use clap::Parser;
use ssrgt::cli::Cli;
use ssrgt::pipeline;

const F1: &str = "GCTAGTCATGCCAGTCAGTTAC";
const R1: &str = "CAGTACGTCAGTTGCAATGCC";
const LEFT: &str = "TCCTTAGCGATTACAGCTTGGCATAGTT";
/// Overlapping reference repeats: `TC` x2 at 0..4 and `TCTG` x3 at 2..14.
const SSR: &str = "TCTCTGTCTGTCTG";
const MID: &str = "TTAGCTTGACCGTAAGCTTAAGC";
const RIGHT: &str = "GGTATCAGCTTGACCGTAAGCTTACGC";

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

fn build_fixture(root: &Path) -> (PathBuf, PathBuf, PathBuf) {
    let primers = root.join("primers.csv");
    fs::write(&primers, format!("PM01,{F1},{R1}\n")).unwrap();

    let reference = root.join("reference.fasta");
    fs::write(
        &reference,
        format!(">PM01 amplicon insert\n{LEFT}{SSR}{MID}{RIGHT}\n"),
    )
    .unwrap();

    let input_dir = root.join("barcodes");
    fs::create_dir_all(&input_dir).unwrap();

    let insert = format!("{LEFT}{SSR}{MID}{RIGHT}");
    let read = format!("{F1}{insert}{}", rc(R1));
    let mut bc = String::new();
    for i in 0..40 {
        bc.push_str(&fastq_record(i, &read));
    }
    fs::write(input_dir.join("bc1.fastq"), bc).unwrap();

    (primers, reference, input_dir)
}

fn run_pipeline(root: &Path, split: bool) -> (PathBuf, PathBuf) {
    let (primers, reference, input_dir) = build_fixture(root);
    let out_dir = root.join(if split { "out_split" } else { "out_merged" });
    let diag = root.join(if split {
        "diag_split.jsonl"
    } else {
        "diag_merged.jsonl"
    });
    let split_arg = if split { "true" } else { "false" };
    let cli = Cli::try_parse_from([
        "ssrgt",
        "-p",
        primers.to_str().unwrap(),
        "-o",
        out_dir.to_str().unwrap(),
        "--flank-discovery",
        "reference_aligned",
        "--reference-fasta",
        reference.to_str().unwrap(),
        "--hit-merge-gap",
        "0",
        "--residual-explain",
        "true",
        "--modal-margin-per-read",
        "0.01",
        "--primer-cluster-filter",
        "false",
        "--split-ssr-regions",
        split_arg,
        "--diagnostics",
        diag.to_str().unwrap(),
        input_dir.to_str().unwrap(),
    ])
    .unwrap();
    pipeline::run(&cli).unwrap();
    (out_dir, diag)
}

fn pm01_diag(path: &Path) -> serde_json::Value {
    let text = fs::read_to_string(path).unwrap();
    text.lines()
        .map(|l| serde_json::from_str::<serde_json::Value>(l).unwrap())
        .find(|v| v["primer"] == "PM01")
        .expect("PM01 diagnostics record")
}

#[test]
fn split_ssr_regions_emits_overlapping_hits_independently() {
    let tmp = tempfile::tempdir().unwrap();
    let (out_split, diag_split) = run_pipeline(tmp.path(), true);
    let rec = pm01_diag(&diag_split);
    let regions = rec["regions"].as_array().unwrap();
    assert_eq!(regions.len(), 2, "regions={regions:?}");
    let got: Vec<(&str, u64, u64, u64)> = regions
        .iter()
        .map(|r| {
            (
                r["motifs"].as_str().unwrap(),
                r["unit"].as_u64().unwrap(),
                r["start"].as_u64().unwrap(),
                r["end"].as_u64().unwrap(),
            )
        })
        .collect();
    let left = LEFT.len() as u64;
    assert_eq!(
        got,
        vec![
            ("TCx2", 2, left, left + 4),
            ("TCTGx3", 4, left + 2, left + 14),
        ],
        "overlapping SSR hits must stay separate and keep their own coordinates"
    );

    let calls = fs::read_to_string(out_split.join("calls.tsv")).unwrap();
    let row: Vec<&str> = calls
        .lines()
        .find(|l| l.starts_with("bc1\tPM01\t"))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(row[6], "2", "n_regions: {row:?}");
    assert_eq!(row[2], "16", "genotype: {row:?}");
    assert_eq!(row[3], "hom", "zygosity: {row:?}");
    assert_eq!(
        row[9], "R0:4:hom:unit=TC;R1:12:hom:unit=TCTG",
        "each region is called independently with its own unit: {row:?}"
    );
}

#[test]
fn disjoint_ssr_regions_emits_nonoverlapping_tiling() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    let primers = root.join("primers.csv");
    fs::write(&primers, format!("PM01,{F1},{R1}\n")).unwrap();
    let reference = root.join("reference.fasta");
    let ssr_ref = "ACACACACGACGACG";
    let ssr_del = "ACACACGACGACG";
    fs::write(
        &reference,
        format!(">PM01 amplicon insert\n{LEFT}{ssr_ref}{MID}{RIGHT}\n"),
    )
    .unwrap();
    let input_dir = root.join("barcodes");
    fs::create_dir_all(&input_dir).unwrap();
    let read_ref = format!("{F1}{LEFT}{ssr_ref}{MID}{RIGHT}{}", rc(R1));
    let read_del = format!("{F1}{LEFT}{ssr_del}{MID}{RIGHT}{}", rc(R1));
    let mut bc = String::new();
    for i in 0..40 {
        bc.push_str(&fastq_record(i, &read_ref));
    }
    for i in 40..80 {
        bc.push_str(&fastq_record(i, &read_del));
    }
    fs::write(input_dir.join("bc1.fastq"), bc).unwrap();
    let out_dir = root.join("out_disjoint");
    let diag = root.join("diag_disjoint.jsonl");
    let cli = Cli::try_parse_from([
        "ssrgt",
        "-p",
        primers.to_str().unwrap(),
        "-o",
        out_dir.to_str().unwrap(),
        "--flank-discovery",
        "reference_aligned",
        "--reference-fasta",
        reference.to_str().unwrap(),
        "--hit-merge-gap",
        "0",
        "--residual-explain",
        "true",
        "--modal-margin-per-read",
        "0.01",
        "--primer-cluster-filter",
        "false",
        "--split-ssr-regions",
        "true",
        "--disjoint-ssr-regions",
        "true",
        "--diagnostics",
        diag.to_str().unwrap(),
        input_dir.to_str().unwrap(),
    ])
    .unwrap();
    pipeline::run(&cli).unwrap();

    let rec = pm01_diag(&diag);
    let regions = rec["regions"].as_array().unwrap();
    assert_eq!(regions.len(), 2, "regions={regions:?}");
    assert_eq!(regions[0]["motifs"], "ACx3");
    assert_eq!(regions[0]["unit"], 2);
    assert_eq!(
        regions[0]["end"].as_u64().unwrap(),
        regions[1]["start"].as_u64().unwrap(),
        "regions must be adjacent, not overlapping"
    );
    assert_eq!(regions[1]["motifs"], "ACGx3");
    assert_eq!(regions[1]["unit"], 3);

    let calls = fs::read_to_string(out_dir.join("calls.tsv")).unwrap();
    let row: Vec<&str> = calls
        .lines()
        .find(|l| l.starts_with("bc1\tPM01\t"))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(row[2], "13/15", "genotype: {row:?}");
    assert_eq!(row[3], "het", "zygosity: {row:?}");
    assert_eq!(row[6], "2", "n_regions: {row:?}");
    assert_eq!(
        row[9], "R0:4/6:het:unit=AC;R1:9:hom:unit=ACG",
        "region_summary: {row:?}"
    );
}

#[test]
fn split_ssr_regions_off_keeps_compound_region() {
    let tmp = tempfile::tempdir().unwrap();
    let (_out, diag) = run_pipeline(tmp.path(), false);
    let rec = pm01_diag(&diag);
    let regions = rec["regions"].as_array().unwrap();
    assert_eq!(regions.len(), 1, "regions={regions:?}");
    assert_eq!(regions[0]["motifs"], "TCx2;TCTGx3");
    assert_eq!(regions[0]["unit"], 2);
    assert_eq!(
        regions[0]["end"].as_u64().unwrap() - regions[0]["start"].as_u64().unwrap(),
        14
    );
}
