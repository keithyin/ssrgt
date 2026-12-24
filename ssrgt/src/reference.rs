//! Reference amplicon FASTA loading and reference-anchored SSR region discovery.
//!
//! The reference FASTA holds one record per primer locus; the first
//! whitespace-delimited token of the header is the internal primer name
//! (`PM01` ... `PM40`, matching the trailing-`F`/`R`-stripped names used by
//! `amplicut::load_primers`).

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use anyhow::{Context, Result};

use crate::measure::{build_region_specs_resolved, MeasureParams};
use crate::model::RegionSpec;
use crate::ssr::find_ssr_hits_raw_v09;

/// Load a reference amplicon FASTA and map primer names to sequences.
///
/// Parses standard FASTA (header lines start with `>`; sequence lines follow
/// until the next header). The key for each record is the first
/// whitespace-delimited token of the header; all sequence lines of a record
/// are concatenated (with surrounding whitespace stripped) into one string.
pub fn load_reference_fasta(path: &Path) -> Result<HashMap<String, String>> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("failed to read reference FASTA {}", path.display()))?;
    Ok(parse_reference_fasta(&text))
}

/// In-memory FASTA parse used by [`load_reference_fasta`] and unit tests.
fn parse_reference_fasta(text: &str) -> HashMap<String, String> {
    let mut map: HashMap<String, String> = HashMap::new();
    let mut current_key: Option<String> = None;
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(header) = line.strip_prefix('>') {
            let key = header
                .split_whitespace()
                .next()
                .unwrap_or_default()
                .to_string();
            if !key.is_empty() {
                current_key = Some(key.clone());
                map.entry(key).or_default();
            } else {
                current_key = None;
            }
        } else if let Some(key) = current_key.as_ref() {
            map.entry(key.clone()).or_default().push_str(line);
        }
    }
    map
}

/// Discover SSR regions on one reference sequence.
///
/// Uses raw v09 hits followed by the non-overlapping tiling resolver and
/// compound-region builder.
pub fn discover_reference_regions(
    ref_seq: &str,
    params: &MeasureParams,
) -> Result<Vec<RegionSpec>> {
    let hits = find_ssr_hits_raw_v09(ref_seq)?;
    Ok(build_region_specs_resolved(ref_seq, &hits, params))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ssr::find_ssr_hits_v09;
    use tempfile::TempDir;

    #[test]
    fn parses_fasta_with_first_header_token_as_key() {
        let text = ">PM01_bnlg439w1 chr1:100-400\nACGTacgt\nTT\n>PM02 something else\nGGCC\n";
        let map = parse_reference_fasta(text);
        assert_eq!(map.len(), 2);
        assert_eq!(map["PM01_bnlg439w1"], "ACGTacgtTT");
        assert_eq!(map["PM02"], "GGCC");
    }

    #[test]
    fn load_reference_fasta_from_file() {
        let tmp = TempDir::new().unwrap();
        let path = tmp.path().join("ref.fasta");
        fs::write(
            &path,
            ">PM01 desc\nAAAACCCCGGGG\nTTTT\n>PM02\nGG\n",
        )
        .unwrap();
        let map = load_reference_fasta(&path).unwrap();
        assert_eq!(map.len(), 2);
        assert_eq!(map["PM01"], "AAAACCCCGGGGTTTT");
        assert_eq!(map["PM02"], "GG");
    }

    #[test]
    fn missing_file_returns_error() {
        let tmp = TempDir::new().unwrap();
        let missing = tmp.path().join("does_not_exist.fasta");
        let err = load_reference_fasta(&missing).unwrap_err();
        assert!(
            err.to_string().contains("does_not_exist.fasta"),
            "error should mention the path: {err}"
        );
    }

    #[test]
    fn discovers_known_ssr_in_reference_sequence() {
        // GAAA repeats flanked by sequence that yields no other v09 hits
        // (checked empirically: this is the only SSR hit in `seq`), with
        // enough flank length for default anchors (anchor_len=24,
        // min_anchor=8).
        let left = "GCTAGCTTACGGATTACAGCTTAGC";
        let right = "GGCCATTGCAAGCTGATCGGCTA";
        let repeat = "GAAAGAAAGAAA";
        let seq = format!("{left}{repeat}{right}");
        let hits = find_ssr_hits_v09(&seq).unwrap();
        assert_eq!(
            hits.len(),
            1,
            "expected exactly one SSR hit in {seq}, got {hits:?}"
        );
        assert_eq!(hits[0].motif, "GAAA");
        assert_eq!(hits[0].start, left.len());
        assert_eq!(hits[0].end, left.len() + repeat.len());

        let params = MeasureParams::default();
        let regions = discover_reference_regions(&seq, &params).unwrap();
        assert_eq!(regions.len(), 1, "expected one region, got {regions:?}");
        let region = &regions[0];
        assert_eq!(region.start, left.len());
        assert_eq!(region.end, left.len() + repeat.len());
        assert_eq!(region.span, repeat.len());
        assert_eq!(region.unit, 4);
        assert_eq!(region.motifs, "GAAAx3");
    }

    #[test]
    fn sequence_without_ssr_yields_no_regions() {
        let seq = "GATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGA";
        let params = MeasureParams::default();
        let regions = discover_reference_regions(seq, &params).unwrap();
        assert!(regions.is_empty());
    }
}