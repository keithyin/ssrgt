//! Opt-in `reference_aligned` region construction and read-to-reference
//! projected length measurement.
//!
//! This module is additive: it does not alter the legacy `reference_anchored`
//! builder or measurement. Regions are built directly from canonical tiled
//! reference SSR hits filtered to groups with at least one `reps >= 3`
//! constituent, and read lengths are measured by aligning each read to the
//! full reference amplicon and projecting core `[start, end)` boundaries via
//! the alignment's reference-to-read boundary map (`t2q`).

use std::collections::{BTreeMap, HashSet};

use crate::measure::{resolve_nonoverlapping_hits, MeasureParams};
use crate::model::{AnchorMode, LocusMeasurement, RegionMeasurement, RegionSpec, SsrHit};
use crate::normalize;
use crate::ref_align::{
    align_read_to_reference, AlignBackend, KmerIndex, RefAlignConfig, RefAligner, RefAlignment,
};

/// Build `reference_aligned` cores directly from reference SSR hits.
///
/// Pipeline:
/// 1. Resolve overlapping/rotated raw hits into the canonical non-overlapping
///    tiling via [`crate::measure::resolve_nonoverlapping_hits`].
/// 2. Group remaining hits with `params.merge_gap` using the same grouping
///    semantics as `measure::group_hits`.
/// 3. Keep a group iff at least one constituent hit has `reps >= 3` (drops
///    isolated 2-copy chance short repeats; compound groups survive if any
///    constituent reaches 3 copies).
/// 4. Convert each retained group directly to one [`RegionSpec`]:
///    `start = min(start)`, `end = max(end)`, `span = end - start`,
///    `unit = min(unit)`, `motifs` = deduplicated `motif x reps` tokens in
///    `(start, unit, reps desc)` order. No anchor-length or neighbour-based
///    dropping, and no anchor-space merging is applied.
/// 5. When `params.split_ssr_regions` is set, step 3's group-level
///    significance gate is kept, but each constituent hit of a retained group
///    becomes its own single-hit [`RegionSpec`] (own `start`/`end`/`unit`/
///    `motif`) instead of one compound region, so touching or overlapping
///    hits are measured and genotyped independently with their own error
///    kernel unit.
/// 6. When both `params.split_ssr_regions` and `params.disjoint_ssr_regions`
///    are set, each retained group is instead decomposed into a canonical
///    non-overlapping tiling of phase-aligned pure-motif subsegments (dynamic
///    programming maximizing covered reference bp). Each emitted region keeps
///    its own motif and repeat unit, and no reference base is covered by two
///    regions. Short phase residuals that cannot be tiled are left as
///    non-SSR spacers.
///
/// Emitted specs carry no anchors (`left_anchor`/`right_anchor` empty,
/// `AnchorMode::Anchor`, zero pads/offsets) because measurement uses alignment
/// projection rather than anchor search. `template` is accepted for interface
/// compatibility and reserved for future validation.
pub fn build_reference_aligned_cores(
    template: &str,
    hits: &[SsrHit],
    params: &MeasureParams,
) -> Vec<RegionSpec> {
    let selected = resolve_nonoverlapping_hits(hits);
    let mut groups = group_hits_aligned(&selected, params.merge_gap);
    // Group-level significance: require max constituent reps >= 3.
    groups.retain(|g| g.iter().any(|h| h.reps >= 3));
    // With `split_ssr_regions`, keep the same group-level significance gate
    // but emit every constituent hit as its own region instead of one
    // compound region. With `disjoint_ssr_regions`, replace overlapping hit
    // intervals by a canonical non-overlapping pure-motif tiling.
    let cores: Vec<(usize, usize, String, usize)> =
        if params.split_ssr_regions && params.disjoint_ssr_regions {
            groups
                .iter()
                .flat_map(|g| disjoint_group_cores(template, g))
                .collect()
        } else {
            let regions: Vec<Vec<&SsrHit>> = if params.split_ssr_regions {
                groups
                    .into_iter()
                    .flat_map(|g| g.into_iter().map(|h| vec![h]))
                    .collect()
            } else {
                groups
            };
            regions.iter().map(|g| group_to_core_aligned(g)).collect()
        };
    cores
        .into_iter()
        .enumerate()
        .map(|(idx, (start, end, motifs, unit))| RegionSpec {
            idx,
            start,
            end,
            span: end.saturating_sub(start),
            motifs,
            unit,
            left_anchor: String::new(),
            right_anchor: String::new(),
            left_mode: AnchorMode::Anchor,
            right_mode: AnchorMode::Anchor,
            pad_l: 0,
            pad_r: 0,
            l_start_t: 0,
            r_start_t: 0,
        })
        .collect()
}

#[derive(Clone, Debug)]
struct TileSegment {
    start: usize,
    end: usize,
    motif: String,
    unit: usize,
    copies: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct TileScore {
    covered: usize,
    good_bp: usize,
    neg_segments: i64,
    unit_sum: usize,
}

/// Canonical non-overlapping tiling for one SSR hit group.
///
/// Candidate segments are phase-aligned sub-intervals of the group's hits
/// whose reference sequence is exactly an integer number of motif copies.
/// Dynamic programming picks a disjoint subset maximizing, in order:
/// covered bp, bp in segments with >= 2 copies, fewer segments, larger unit
/// sum. Uncovered positions remain non-SSR spacers.
fn disjoint_group_cores(template: &str, group: &[&SsrHit]) -> Vec<(usize, usize, String, usize)> {
    if group.is_empty() {
        return Vec::new();
    }
    let lo = group.iter().map(|h| h.start).min().unwrap_or(0);
    let hi = group.iter().map(|h| h.end).max().unwrap_or(0);
    if hi <= lo || hi > template.len() {
        return vec![group_to_core_aligned(group)];
    }
    let mut segs: Vec<TileSegment> = Vec::new();
    for h in group {
        if h.unit == 0 || h.end <= h.start || h.end > template.len() {
            continue;
        }
        let mut a = h.start;
        while a + h.unit <= h.end {
            let mut b = a + h.unit;
            while b <= h.end {
                let copies = (b - a) / h.unit;
                if let Some(sub) = template.get(a..b) {
                    if sub == h.motif.repeat(copies) {
                        segs.push(TileSegment {
                            start: a,
                            end: b,
                            motif: h.motif.clone(),
                            unit: h.unit,
                            copies,
                        });
                    }
                }
                b += h.unit;
            }
            a += h.unit;
        }
    }
    if segs.is_empty() {
        // Defensive fallback for manually supplied hits that do not match
        // the template: preserve the legacy compound group.
        return vec![group_to_core_aligned(group)];
    }
    segs.sort_by(|a, b| {
        (a.start, a.end, a.unit, a.motif.as_str(), a.copies).cmp(&(
            b.start,
            b.end,
            b.unit,
            b.motif.as_str(),
            b.copies,
        ))
    });
    segs.dedup_by(|a, b| {
        a.start == b.start
            && a.end == b.end
            && a.unit == b.unit
            && a.motif == b.motif
            && a.copies == b.copies
    });

    let n = hi - lo;
    let mut segs_at: Vec<Vec<usize>> = vec![Vec::new(); n + 1];
    for (si, seg) in segs.iter().enumerate() {
        segs_at[seg.start - lo].push(si);
    }
    let zero = TileScore {
        covered: 0,
        good_bp: 0,
        neg_segments: 0,
        unit_sum: 0,
    };
    let mut dp: Vec<Option<TileScore>> = vec![None; n + 1];
    let mut choice: Vec<Option<(usize, Option<usize>)>> = vec![None; n + 1];
    dp[0] = Some(zero);
    for p in 0..=n {
        let Some(cur) = dp[p] else {
            continue;
        };
        if p < n {
            let better = dp[p + 1].is_none_or(|old| cur > old);
            if better {
                dp[p + 1] = Some(cur);
                choice[p + 1] = Some((p, None));
            }
        }
        for &si in &segs_at[p] {
            let seg = &segs[si];
            let len = seg.end - seg.start;
            let cand = TileScore {
                covered: cur.covered + len,
                good_bp: cur.good_bp + if seg.copies >= 2 { len } else { 0 },
                neg_segments: cur.neg_segments - 1,
                unit_sum: cur.unit_sum + seg.unit,
            };
            let q = seg.end - lo;
            let better = dp[q].is_none_or(|old| cand > old);
            if better {
                dp[q] = Some(cand);
                choice[q] = Some((p, Some(si)));
            }
        }
    }
    let mut picked: Vec<TileSegment> = Vec::new();
    let mut p = n;
    while p > 0 {
        match choice[p] {
            Some((prev, seg)) => {
                if let Some(si) = seg {
                    picked.push(segs[si].clone());
                }
                p = prev;
            }
            None => break,
        }
    }
    picked.reverse();
    picked
        .into_iter()
        .map(|seg| {
            (
                seg.start,
                seg.end,
                format!("{}x{}", seg.motif, seg.copies),
                seg.unit,
            )
        })
        .collect()
}

fn group_hits_aligned<'a>(hits: &'a [SsrHit], merge_gap: usize) -> Vec<Vec<&'a SsrHit>> {
    let mut hs: Vec<&SsrHit> = hits.iter().collect();
    hs.sort_by(|a, b| {
        a.start
            .cmp(&b.start)
            .then_with(|| a.end.cmp(&b.end))
            .then_with(|| a.unit.cmp(&b.unit))
    });
    let mut groups: Vec<Vec<&SsrHit>> = Vec::new();
    for r in hs {
        if let Some(g) = groups.last_mut() {
            let cur_e = g.iter().map(|h| h.end).max().unwrap_or(0);
            if r.start <= cur_e.saturating_add(merge_gap) {
                g.push(r);
                continue;
            }
        }
        groups.push(vec![r]);
    }
    groups
}

fn group_to_core_aligned(g: &[&SsrHit]) -> (usize, usize, String, usize) {
    let start = g.iter().map(|r| r.start).min().unwrap_or(0);
    let end = g.iter().map(|r| r.end).max().unwrap_or(0);
    let unit = g.iter().map(|r| r.unit).min().unwrap_or(0);
    let mut sorted: Vec<&SsrHit> = g.to_vec();
    sorted.sort_by(|a, b| {
        a.start
            .cmp(&b.start)
            .then_with(|| a.unit.cmp(&b.unit))
            .then_with(|| b.reps.cmp(&a.reps))
    });
    let mut seen = HashSet::new();
    let mut motifs: Vec<String> = Vec::new();
    for r in sorted {
        let tok = format!("{}x{}", r.motif, r.reps);
        if seen.insert(tok.clone()) {
            motifs.push(tok);
        }
    }
    (start, end, motifs.join(";"), unit)
}

/// Basic read-level alignment quality gate selected from Stream D's
/// empirical sweep on the filtered amplicon reads: reject severely truncated
/// reads (`read_len / reference_len < 0.45`) and alignments whose
/// substitution identity `matches / (matches + mismatches)` is below 0.85.
/// On the panel this drops ~0.02% of reads (truncated junk / off-target) while
/// retaining all genuine-control reads and never emptying a locus.
fn alignment_passes_gate(aln: &RefAlignment, read_len: usize, template_len: usize) -> bool {
    if template_len > 0 && (read_len as f64) < 0.45 * template_len as f64 {
        return false;
    }
    let sub_total = aln.matches as u64 + aln.mismatches as u64;
    if sub_total > 0 && (aln.matches as f64) / (sub_total as f64) < 0.85 {
        return false;
    }
    true
}

/// Whether a pure-single-motif core can use the sub-unit deletion cleanup:
/// same eligibility criteria as stage-2 normalization (`unit > 0`,
/// `span % unit == 0`, template purity >= `min_template_purity`).
fn pure_subunit_eligible(template: &str, spec: &RegionSpec, params: &MeasureParams) -> bool {
    spec.unit > 0
        && spec.span.is_multiple_of(spec.unit)
        && normalize::template_region_purity(
            template.as_bytes(),
            spec.start,
            spec.end,
            &spec.motifs,
            spec.unit,
        ) >= params.normalize_cfg.min_template_purity
}

/// Measure one locus by projecting `reference_aligned` cores through
/// read-to-reference alignments.
///
/// - Core regions are built with [`build_reference_aligned_cores`] from
///   `template` and raw `hits`.
/// - Each read is aligned to the full reference with
///   [`align_read_to_reference`]. `None` or an invalid boundary map
///   (`t2q.len() != template.len() + 1`, non-monotonic, coordinates exceeding
///   the read length, or projected length overflowing `i32`) increments
///   `n_missing` on **every** region and skips the read. Negative lengths are
///   never clamped or recorded.
/// - For each core `[start, end)`: `l = t2q[start]`, `r = t2q[end]`,
///   `raw_len = (r - l) as i32`. Zero-length projections (true core deletions)
///   are valid and recorded as `0`.
/// - Stage-2 repeat-boundary normalization is intentionally **not** applied
///   in this strategy: alignment projection already returns the full read
///   interval between reference core boundaries, and empirical evaluation on
///   this panel showed `normalize_read_len` rewrites many on-grid alleles
///   (including adjacent-repeat windows) and reduces cross-run call
///   consistency. `counts_raw`, `counts_ext`, `counts_adj`, and `counts` all
///   record the projection length `raw_len`.
/// - For multi-region loci, `vec_counts` receives the complete final length
///   vector for every successfully aligned read (all regions are always
///   measured together under a valid alignment).
/// - Legacy `refine_mode_specs` and residual explanation are not run here.
pub fn measure_locus_reference_aligned(
    seqs: &[String],
    template: Option<&str>,
    hits: &[SsrHit],
    params: &MeasureParams,
    align_cfg: &RefAlignConfig,
) -> LocusMeasurement {
    let Some(template_str) = template.filter(|t| !t.is_empty()) else {
        return measure_locus_reference_aligned_with(
            seqs,
            template,
            hits,
            params,
            align_cfg,
            align_read_to_reference,
        );
    };
    let mut aligner = RefAligner::new(*align_cfg);
    let kmer_index = match align_cfg.backend {
        AlignBackend::BioBanded { k, .. } => Some(KmerIndex::new(template_str, k)),
        _ => None,
    };
    measure_locus_reference_aligned_with(
        seqs,
        template,
        hits,
        params,
        align_cfg,
        |reference, read, _cfg| match &kmer_index {
            Some(index) => aligner.align_with_prehash(reference, read, index),
            None => aligner.align(reference, read),
        },
    )
}

fn measure_locus_reference_aligned_with<F>(
    seqs: &[String],
    template: Option<&str>,
    hits: &[SsrHit],
    params: &MeasureParams,
    align_cfg: &RefAlignConfig,
    mut align_fn: F,
) -> LocusMeasurement
where
    F: FnMut(&str, &str, &RefAlignConfig) -> Option<RefAlignment>,
{
    let mut raw_len_counts: BTreeMap<usize, u64> = BTreeMap::new();
    for s in seqs {
        *raw_len_counts.entry(s.len()).or_insert(0) += 1;
    }
    let template_len = match template {
        Some(t) if !t.is_empty() => t.len(),
        _ => 0,
    };
    let mut out = LocusMeasurement {
        barcode: String::new(),
        primer: String::new(),
        n_reads: seqs.len() as u64,
        template_len,
        raw_len_counts,
        regions: Vec::new(),
        vec_counts: BTreeMap::new(),
    };
    let Some(template) = template else {
        return out;
    };
    if template.is_empty() {
        return out;
    }
    let specs = build_reference_aligned_cores(template, hits, params);
    if specs.is_empty() {
        return out;
    }
    let t_len = template.len();
    let sub_unit_cleanup: Vec<bool> = specs
        .iter()
        .map(|sp| pure_subunit_eligible(template, sp, params))
        .collect();
    let mut regions: Vec<RegionMeasurement> = specs
        .into_iter()
        .map(|spec| RegionMeasurement {
            spec,
            k_left: 0,
            k_right: 0,
            counts_adj: BTreeMap::new(),
            counts_ext: BTreeMap::new(),
            counts_raw: BTreeMap::new(),
            counts: BTreeMap::new(),
            n_missing: 0,
        })
        .collect();
    let multi = regions.len() > 1;
    let mut vec_counts: BTreeMap<Vec<i32>, u64> = BTreeMap::new();
    if seqs.is_empty() {
        out.regions = regions;
        return out;
    }

    for sq in seqs {
        let read = sq.as_bytes();
        let read_len = read.len();
        let missing_all = |regions: &mut [RegionMeasurement]| {
            for rg in regions.iter_mut() {
                rg.n_missing += 1;
            }
        };
        let Some(aln) = align_fn(template, sq.as_str(), align_cfg) else {
            missing_all(&mut regions);
            continue;
        };
        if !alignment_passes_gate(&aln, read_len, t_len) {
            missing_all(&mut regions);
            continue;
        }
        let valid = aln.t2q.len() == t_len + 1
            && aln.t2q.windows(2).all(|w| w[0] <= w[1])
            && aln.t2q.last().is_some_and(|&v| (v as usize) <= read_len)
            && regions.iter().all(|rg| {
                let sp = &rg.spec;
                sp.start <= sp.end
                    && sp.end <= t_len
                    && (aln.t2q[sp.end] as i64 - aln.t2q[sp.start] as i64) <= i32::MAX as i64
            });
        if !valid {
            missing_all(&mut regions);
            continue;
        }
        let mut vals: Vec<i32> = Vec::with_capacity(regions.len());
        for (ridx, rg) in regions.iter_mut().enumerate() {
            let l = aln.t2q[rg.spec.start] as i64;
            let r = aln.t2q[rg.spec.end] as i64;
            debug_assert!(r >= l && r <= read_len as i64);
            let raw_len = (r - l) as i32;
            let mut final_len = raw_len;
            if sub_unit_cleanup[ridx]
                && raw_len > 0
                && (raw_len as usize) < rg.spec.unit
                && normalize::find_canonical_tract(
                    read,
                    l,
                    r,
                    &rg.spec.motifs,
                    rg.spec.unit,
                    &params.normalize_cfg,
                )
                .is_none()
            {
                // A residual 1..unit-1 projection with no canonical repeat tract
                // represents a fully deleted core (e.g. PM17 start-boundary
                // deletion placement), not a partial repeat unit.
                final_len = 0;
            }
            *rg.counts_raw.entry(raw_len).or_insert(0) += 1;
            *rg.counts_ext.entry(raw_len).or_insert(0) += 1;
            *rg.counts_adj.entry(final_len).or_insert(0) += 1;
            *rg.counts.entry(final_len).or_insert(0) += 1;
            vals.push(final_len);
        }
        if multi {
            *vec_counts.entry(vals).or_insert(0) += 1;
        }
    }
    out.regions = regions;
    out.vec_counts = vec_counts;
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::measure::MeasureParams;
    use crate::ref_align::{AffineScores, AlignBackend, RefAlignConfig};
    use crate::ssr::find_ssr_hits_raw_v09;

    fn cfg() -> RefAlignConfig {
        RefAlignConfig::new(
            AlignBackend::Edlib,
            AffineScores {
                match_score: 2,
                mismatch: -4,
                gap_open: -4,
                gap_extend: -2,
            },
        )
    }

    fn fake_alignment(t2q: Vec<u32>) -> RefAlignment {
        RefAlignment {
            t2q,
            score: 0,
            matches: 0,
            mismatches: 0,
            inserted: 0,
            deleted: 0,
            edits: 0,
            identity: 1.0,
        }
    }

    fn hit(start: usize, end: usize, motif: &str, unit: usize, reps: usize) -> SsrHit {
        SsrHit {
            start,
            end,
            motif: motif.to_string(),
            unit,
            reps,
        }
    }

    #[test]
    fn core_builder_keeps_three_copy_and_drops_isolated_two_copy() {
        let mut template = String::new();
        template.push_str("GCTAGCTTACGGATTACAGCTTAGCGGCCA");
        let isolated_two = template.len();
        template.push_str("AGAG"); // isolated 2-copy: dropped
        template.push_str("GTCAGTTGCAATGCCAGGATCAGCTTGACC");
        template.push_str("TTGGCAATCTAGGCATTGACCTAGGCTCA");
        let three = template.len();
        template.push_str("AGAGAG"); // 3-copy: kept
        template.push_str("AGAG"); // adjacent 2-copy merges with the 3-copy group
        template.push_str("GTCAGTTGCAATGCCAGGATCAGCTTGACC");
        let hits = vec![
            hit(isolated_two, isolated_two + 4, "AG", 2, 2),
            hit(three, three + 6, "AG", 2, 3),
            hit(three + 6, three + 10, "AG", 2, 2),
        ];
        let params = MeasureParams::default();
        let specs = build_reference_aligned_cores(&template, &hits, &params);
        assert_eq!(specs.len(), 1, "specs={specs:?}");
        assert_eq!((specs[0].start, specs[0].end), (three, three + 6));
        // The same-unit adjacent AGx2 is collapsed into the maximal AGx3
        // candidate by resolve_nonoverlapping_hits.
        assert_eq!(specs[0].motifs, "AGx3");
    }

    #[test]
    fn core_builder_drops_isolated_two_copy_group() {
        let mut template = String::new();
        let f1 = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        template.push_str(f1);
        let two = template.len();
        template.push_str("AGAG"); // 2-copy unit2 4bp
        let sep = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        template.push_str(sep);
        let three = template.len();
        template.push_str("AGAGAG");
        let hits = vec![
            hit(two, two + 4, "AG", 2, 2),
            hit(three, three + 6, "AG", 2, 3),
        ];
        let params = MeasureParams::default();
        let specs = build_reference_aligned_cores(&template, &hits, &params);
        assert_eq!(specs.len(), 1);
        assert_eq!(
            (specs[0].start, specs[0].end, specs[0].span),
            (three, three + 6, 6)
        );
        assert_eq!(specs[0].idx, 0);
        assert_eq!(specs[0].unit, 2);
        assert_eq!(specs[0].motifs, "AGx3");
        assert_eq!(specs[0].left_anchor, "");
        assert_eq!(specs[0].right_anchor, "");
        assert_eq!(specs[0].pad_l, 0);
        assert_eq!(specs[0].pad_r, 0);
        assert_eq!(specs[0].left_mode, AnchorMode::Anchor);
        assert_eq!(specs[0].right_mode, AnchorMode::Anchor);
    }

    #[test]
    fn core_builder_keeps_adjacent_cores_and_computes_compound_group() {
        // Build a template with two separated qualifying cores and one
        // compound group containing a 2-copy and a 3-copy constituent.
        let mut template = String::new();
        template.push_str("GCTAGCTTACGGATTACAGCTTAGCGGCCA");
        let c1 = template.len();
        template.push_str("GAGAGAGA"); // GAGAx2 (8bp) not qualifying alone
        let c1b = template.len();
        template.push_str("AGAGAG"); // AGx3 (6bp), adjacent within merge_gap
        let sep = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        template.push_str(sep);
        let c2 = template.len();
        template.push_str("CTCTCT"); // CTx3
        let _ = c1b;
        let hits = vec![
            hit(c1, c1 + 8, "GAGA", 4, 2),
            hit(c1 + 8, c1 + 14, "AG", 2, 3),
            hit(c2, c2 + 6, "CT", 2, 3),
        ];
        let params = MeasureParams::default();
        let specs = build_reference_aligned_cores(&template, &hits, &params);
        assert_eq!(specs.len(), 2, "specs={specs:?}");
        assert_eq!(
            (specs[0].start, specs[0].end, specs[0].span),
            (c1, c1 + 14, 14)
        );
        // unit=min(4,2)=2; tokens order by start then unit
        assert_eq!(specs[0].unit, 2);
        assert_eq!(specs[0].motifs, "GAGAx2;AGx3");
        assert_eq!(
            (specs[1].start, specs[1].end, specs[1].span),
            (c2, c2 + 6, 6)
        );
        assert_eq!(specs[1].motifs, "CTx3");
        assert_eq!(specs[1].idx, 1);
    }

    #[test]
    fn core_builder_resolves_overlapping_rotations_before_grouping() {
        let mut template = String::new();
        template.push_str("GCTAGCTTACGGATTACAGCTTAGCGGCCA");
        let off = template.len();
        template.push_str("AGAGTAGTAG"); // resolved AGx2.. + TAGx? (reps2) filtered out
        template.push_str("GTCAGTTGCAATGCCAGGATCAGCTTGACC");
        let hits = vec![
            hit(off, off + 4, "AG", 2, 2),
            hit(off + 2, off + 8, "AGT", 3, 2),
            hit(off + 3, off + 9, "GTA", 3, 2),
            hit(off + 4, off + 10, "TAG", 3, 2),
        ];
        let params = MeasureParams::default();
        let specs = build_reference_aligned_cores(&template, &hits, &params);
        assert!(
            specs.is_empty(),
            "all 2-copy hits must be dropped: {specs:?}"
        );
    }

    #[test]
    fn split_ssr_regions_emits_touching_hits_independently() {
        let mut template = String::new();
        template.push_str("GCTAGCTTACGGATTACAGCTTAGCGGCCA");
        let c1 = template.len();
        template.push_str("GAGAGAGA"); // GAGAx2 (8bp)
        template.push_str("AGAGAG"); // AGx3 (6bp), touching at c1 + 8
        let hits = vec![
            hit(c1, c1 + 8, "GAGA", 4, 2),
            hit(c1 + 8, c1 + 14, "AG", 2, 3),
        ];

        let merged_params = MeasureParams::default();
        let merged = build_reference_aligned_cores(&template, &hits, &merged_params);
        assert_eq!(merged.len(), 1, "default stays compound: {merged:?}");
        assert_eq!(merged[0].motifs, "GAGAx2;AGx3");

        let split_params = MeasureParams {
            split_ssr_regions: true,
            ..MeasureParams::default()
        };
        let specs = build_reference_aligned_cores(&template, &hits, &split_params);
        assert_eq!(specs.len(), 2, "specs={specs:?}");
        assert_eq!(
            (
                specs[0].start,
                specs[0].end,
                specs[0].unit,
                specs[0].motifs.as_str()
            ),
            (c1, c1 + 8, 4, "GAGAx2")
        );
        assert_eq!(
            (
                specs[1].start,
                specs[1].end,
                specs[1].unit,
                specs[1].motifs.as_str()
            ),
            (c1 + 8, c1 + 14, 2, "AGx3")
        );
    }

    #[test]
    fn split_ssr_regions_emits_overlapping_periods_independently() {
        let left = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        let right = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        let template = format!("{left}TCTCTGTCTGTCTG{right}");
        let off = left.len();
        let hits = vec![
            hit(off, off + 4, "TC", 2, 2),
            hit(off + 2, off + 14, "TCTG", 4, 3),
        ];

        let split_params = MeasureParams {
            split_ssr_regions: true,
            ..MeasureParams::default()
        };
        let specs = build_reference_aligned_cores(&template, &hits, &split_params);
        assert_eq!(specs.len(), 2, "specs={specs:?}");
        assert_eq!(
            (
                specs[0].start,
                specs[0].end,
                specs[0].span,
                specs[0].unit,
                specs[0].motifs.as_str()
            ),
            (off, off + 4, 4, 2, "TCx2")
        );
        assert_eq!(
            (
                specs[1].start,
                specs[1].end,
                specs[1].span,
                specs[1].unit,
                specs[1].motifs.as_str()
            ),
            (off + 2, off + 14, 12, 4, "TCTGx3")
        );

        let merged_params = MeasureParams::default();
        let merged = build_reference_aligned_cores(&template, &hits, &merged_params);
        assert_eq!(merged.len(), 1, "default stays compound: {merged:?}");
        assert_eq!(merged[0].motifs, "TCx2;TCTGx3");
        assert_eq!(merged[0].unit, 2);
        assert_eq!((merged[0].start, merged[0].end), (off, off + 14));
    }

    #[test]
    fn split_ssr_regions_keeps_group_level_significance_gate() {
        let template =
            "GCTAGCTTACGGATTACAGCTTAGCGGCCATCTCTGTCTGTCTGGTCAGTTGCAATGCCAGGATCAGCTTGACCTCTCT";
        let pair = template.find("TCTCTGTCTGTCTG").unwrap();
        let isolated_two = template.rfind("TCTCT").unwrap();
        let hits = vec![
            hit(pair, pair + 4, "TC", 2, 2),
            hit(pair + 2, pair + 14, "TCTG", 4, 3),
            hit(isolated_two, isolated_two + 4, "TC", 2, 2),
        ];
        let params = MeasureParams {
            split_ssr_regions: true,
            ..MeasureParams::default()
        };
        let specs = build_reference_aligned_cores(template, &hits, &params);
        assert_eq!(specs.len(), 2, "specs={specs:?}");
        assert_eq!(specs[0].motifs, "TCx2");
        assert_eq!(specs[1].motifs, "TCTGx3");
    }

    #[test]
    fn disjoint_ssr_regions_tiles_overlapping_periods_without_double_counting() {
        let left = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        let right = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        let template = format!("{left}ACACACACGACGACG{right}");
        let off = left.len();
        let hits = vec![
            hit(off, off + 8, "AC", 2, 4),
            hit(off + 6, off + 15, "ACG", 3, 3),
        ];
        let params = MeasureParams {
            split_ssr_regions: true,
            disjoint_ssr_regions: true,
            repeat_normalize: false,
            ..MeasureParams::default()
        };
        let specs = build_reference_aligned_cores(&template, &hits, &params);
        assert_eq!(specs.len(), 2, "specs={specs:?}");
        assert_eq!(
            (
                specs[0].start,
                specs[0].end,
                specs[0].span,
                specs[0].unit,
                specs[0].motifs.as_str()
            ),
            (off, off + 6, 6, 2, "ACx3")
        );
        assert_eq!(
            (
                specs[1].start,
                specs[1].end,
                specs[1].span,
                specs[1].unit,
                specs[1].motifs.as_str()
            ),
            (off + 6, off + 15, 9, 3, "ACGx3")
        );
        assert!(specs[0].end <= specs[1].start, "regions must not overlap");

        // A read deleting one AC is aligned left-of-boundary: only the AC
        // region loses 2bp; ACG stays 9bp. Total union length is 13.
        let seqs = vec![format!("{left}ACACACGACGACG{right}")];
        let m = measure_locus_reference_aligned(
            &seqs,
            Some(&template),
            &hits,
            &params,
            &RefAlignConfig::default(),
        );
        assert_eq!(m.regions.len(), 2);
        assert_eq!(m.regions[0].counts_raw.get(&4), Some(&1));
        assert_eq!(m.regions[1].counts_raw.get(&9), Some(&1));
        assert_eq!(m.vec_counts.get(&vec![4, 9]), Some(&1));
    }

    #[test]
    fn disjoint_ssr_regions_tiles_touching_hits() {
        let mut template = String::new();
        template.push_str("GCTAGCTTACGGATTACAGCTTAGCGGCCA");
        let c1 = template.len();
        template.push_str("GAGAGAGA");
        template.push_str("AGAGAG");
        let hits = vec![
            hit(c1, c1 + 8, "GAGA", 4, 2),
            hit(c1 + 8, c1 + 14, "AG", 2, 3),
        ];
        let params = MeasureParams {
            split_ssr_regions: true,
            disjoint_ssr_regions: true,
            ..MeasureParams::default()
        };
        let specs = build_reference_aligned_cores(&template, &hits, &params);
        assert_eq!(specs.len(), 2, "specs={specs:?}");
        assert_eq!(
            (specs[0].start, specs[0].end, specs[0].motifs.as_str()),
            (c1, c1 + 8, "GAGAx2")
        );
        assert_eq!(
            (specs[1].start, specs[1].end, specs[1].motifs.as_str()),
            (c1 + 8, c1 + 14, "AGx3")
        );
    }

    #[test]
    fn disjoint_ssr_regions_leaves_unphaseable_gap_as_spacer() {
        // PM21-like 1bp overlap between CTAAx2 and ACx3: neither motif can
        // tile the odd-length union, so the 1bp residual stays uncovered.
        let left = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        let right = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        let template = format!("{left}CTAACTAACACAC{right}");
        let off = left.len();
        let hits = vec![
            hit(off, off + 8, "CTAA", 4, 2),
            hit(off + 7, off + 13, "AC", 2, 3),
        ];
        let params = MeasureParams {
            split_ssr_regions: true,
            disjoint_ssr_regions: true,
            ..MeasureParams::default()
        };
        let specs = build_reference_aligned_cores(&template, &hits, &params);
        assert!(!specs.is_empty());
        let mut covered = 0usize;
        for w in specs.windows(2) {
            assert!(
                w[0].end <= w[1].start,
                "regions must be disjoint: {specs:?}"
            );
        }
        for sp in &specs {
            assert_eq!(sp.span % sp.unit, 0, "region must stay on its unit grid");
            covered += sp.span;
        }
        assert!(covered <= off + 13 - off, "cannot exceed union span");
        assert_eq!(covered, 12, "expected 1bp spacer: {specs:?}");
    }

    #[test]
    fn split_overlapping_regions_are_measured_independently() {
        let left = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        let right = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        let template = format!("{left}TCTCTGTCTGTCTG{right}");
        let off = left.len();
        let hits = vec![
            hit(off, off + 4, "TC", 2, 2),
            hit(off + 2, off + 14, "TCTG", 4, 3),
        ];
        let params = MeasureParams {
            split_ssr_regions: true,
            repeat_normalize: false,
            ..MeasureParams::default()
        };
        let seqs = vec![template.clone()];
        let m = measure_locus_reference_aligned(&seqs, Some(&template), &hits, &params, &cfg());
        assert_eq!(m.regions.len(), 2);
        assert_eq!(m.regions[0].counts_raw.get(&4), Some(&1));
        assert_eq!(m.regions[1].counts_raw.get(&12), Some(&1));
        assert_eq!(m.vec_counts.get(&vec![4, 12]), Some(&1));
        for rg in &m.regions {
            assert_eq!(rg.n_missing, 0);
        }
    }

    #[test]
    fn stub_aligner_maps_insertion_to_right_region_boundary() {
        // Reference: AAA CCC; read inserts T at boundary between A and C.
        // Boundary mapping keeps t2q[3] before insertion (right-region rule).
        let reference = "AAACCC";
        let read = "AAATCCC";
        let aln = align_read_to_reference(reference, read, &cfg()).unwrap();
        assert_eq!(aln.t2q.len(), reference.len() + 1);
        assert_eq!(aln.t2q[0], 0);
        assert_eq!(
            aln.t2q[3], 3,
            "insertion at boundary 3 assigned to right region"
        );
        assert_eq!(aln.t2q[4], 5);
        assert_eq!(aln.t2q[6], 7);
    }

    fn make_t2q_with_cores(ref_len: usize, cores: &[(usize, usize, i32)]) -> Vec<u32> {
        // Piecewise-monotonic boundary map: identity between cores; within each
        // core, projected length = span + delta with the boundary at `start`
        // mapping before the delta (insertions at `start` belong to the core).
        let mut t2q = vec![0u32; ref_len + 1];
        let mut offset: i64 = 0;
        let mut last = 0usize;
        let mut first = true;
        for &(start, end, delta) in cores {
            let from = if first { 0 } else { last + 1 };
            for i in from..=start {
                t2q[i] = (i as i64 + offset) as u32;
            }
            let span = end - start;
            let new_len = span as i64 + delta as i64;
            assert!(new_len >= 0);
            let base = start as i64 + offset;
            for i in start..=end {
                let frac = ((i - start) as i64 * new_len) / span as i64;
                t2q[i] = (base + frac) as u32;
            }
            offset += delta as i64;
            last = end;
            first = false;
        }
        let from = if first { 0 } else { last + 1 };
        for i in from..=ref_len {
            t2q[i] = (i as i64 + offset) as u32;
        }
        t2q
    }

    #[test]
    fn simple_expansion_contraction_deletion_projection_counts() {
        let left = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        let right = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        let ref_repeat = "AGAGAGAGAGAG"; // AGx6 = 12bp
        let template = format!("{left}{ref_repeat}{right}");
        let start = left.len();
        let end = start + ref_repeat.len();
        let params = MeasureParams {
            repeat_normalize: false,
            ..MeasureParams::default()
        };
        let hits = vec![hit(start, end, "AG", 2, 6)];
        let specs = build_reference_aligned_cores(&template, &hits, &params);
        assert_eq!(specs.len(), 1);
        assert_eq!((specs[0].start, specs[0].end), (start, end));

        let read_expanded = format!("{left}{}{right}", "AG".repeat(9)); // +6bp
        let read_contracted = format!("{left}{}{right}", "AG".repeat(3)); // -6bp
        let read_del = format!("{left}{right}"); // -12bp -> zero length
        let seqs = vec![
            read_expanded.clone(),
            read_contracted.clone(),
            read_del.clone(),
        ];
        let m = measure_locus_reference_aligned_with(
            &seqs,
            Some(&template),
            &hits,
            &params,
            &cfg(),
            |t, r, _c| {
                let delta = if r == read_expanded {
                    6
                } else if r == read_contracted {
                    -6
                } else if r == read_del {
                    -12
                } else {
                    0
                };
                Some(fake_alignment(make_t2q_with_cores(
                    t.len(),
                    &[(start, end, delta)],
                )))
            },
        );
        assert_eq!(m.regions.len(), 1);
        let rg = &m.regions[0];
        assert_eq!(rg.counts_raw.get(&18), Some(&1));
        assert_eq!(rg.counts_raw.get(&6), Some(&1));
        assert_eq!(rg.counts_raw.get(&0), Some(&1), "deletion recorded as 0");
        assert_eq!(rg.counts_ext, rg.counts_raw);
        assert_eq!(rg.counts_adj, rg.counts_raw);
        assert_eq!(rg.counts, rg.counts_raw);
        assert_eq!(rg.n_missing, 0);
        assert!(
            m.vec_counts.is_empty(),
            "single-region locus has empty vec_counts"
        );

        // The real stub aligner must reproduce the exact template length.
        // (Full-repeat deletion projections are aligner tie-break dependent:
        // unit-cost edlib may keep one matching repeat base, while affine
        // scoring prefers a single gap; both are non-negative/non-missing.)
        let exact = measure_locus_reference_aligned(
            &[template.clone()],
            Some(&template),
            &hits,
            &params,
            &cfg(),
        );
        assert_eq!(exact.regions[0].n_missing, 0);
        assert_eq!(exact.regions[0].counts_raw.get(&12), Some(&1));
    }

    #[test]
    fn multiple_regions_vec_counts_include_all_successful_reads() {
        let left = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        let mid = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        let right = "TTGGCAATCTAGGCATTGACCTAGGCTCA";
        let rep1 = "AGAGAGAGAGAG"; // AGx6 12bp
        let rep2 = "CTCTCTCT"; // CTx4 8bp
        let template = format!("{left}{rep1}{mid}{rep2}{right}");
        let s1 = left.len();
        let e1 = s1 + rep1.len();
        let s2 = e1 + mid.len();
        let e2 = s2 + rep2.len();
        let params = MeasureParams {
            repeat_normalize: false,
            ..MeasureParams::default()
        };
        let hits = vec![hit(s1, e1, "AG", 2, 6), hit(s2, e2, "CT", 2, 4)];
        let specs = build_reference_aligned_cores(&template, &hits, &params);
        assert_eq!(specs.len(), 2, "specs={specs:?}");
        let read_a = format!("{left}{}{mid}{}{right}", "AG".repeat(8), "CT".repeat(5));
        let read_b = format!("{left}{mid}{rep2}{right}");
        let read_c = format!("{left}{rep1}{mid}{right}");
        let seqs = vec![read_a.clone(), read_b.clone(), read_c.clone()];
        let m = measure_locus_reference_aligned_with(
            &seqs,
            Some(&template),
            &hits,
            &params,
            &cfg(),
            |t, r, _c| {
                let (delta1, delta2) = if r == read_a {
                    (4, 2)
                } else if r == read_b {
                    (-12, 0)
                } else if r == read_c {
                    (0, -8)
                } else {
                    (0, 0)
                };
                Some(fake_alignment(make_t2q_with_cores(
                    t.len(),
                    &[(s1, e1, delta1), (s2, e2, delta2)],
                )))
            },
        );
        assert_eq!(m.regions.len(), 2);
        let sum: u64 = m.vec_counts.values().sum();
        assert_eq!(
            sum, 3,
            "all successfully aligned reads appear in vec_counts"
        );
        assert_eq!(m.vec_counts.get(&vec![16, 10]), Some(&1));
        assert_eq!(m.vec_counts.get(&vec![0, 8]), Some(&1));
        assert_eq!(m.vec_counts.get(&vec![12, 0]), Some(&1));
        assert_eq!(m.regions[0].counts_raw.get(&12), Some(&1));
        assert_eq!(m.regions[0].counts_raw.get(&0), Some(&1));
        assert_eq!(m.regions[0].counts_raw.get(&16), Some(&1));
        assert_eq!(m.regions[1].counts_raw.get(&8), Some(&1));
        assert_eq!(m.regions[1].counts_raw.get(&0), Some(&1));
        assert_eq!(m.regions[1].counts_raw.get(&10), Some(&1));
        for rg in &m.regions {
            assert_eq!(rg.n_missing, 0);
            assert!(rg.counts_raw.keys().all(|&k| k >= 0));
            assert_eq!(rg.counts_adj, rg.counts_raw);
            assert_eq!(rg.counts, rg.counts_raw);
        }
        assert_eq!(m.vec_counts.values().sum::<u64>(), 3);
    }

    #[test]
    fn alignment_failure_increments_missing_everywhere() {
        let left = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        let right = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        let template = format!("{left}{}{right}", "AG".repeat(6));
        let hits = find_ssr_hits_raw_v09(&template).unwrap();
        let params = MeasureParams {
            repeat_normalize: false,
            ..MeasureParams::default()
        };
        let seqs = vec![format!("{left}{}{right}", "AG".repeat(6))];
        let m = measure_locus_reference_aligned_with(
            &seqs,
            Some(&template),
            &hits,
            &params,
            &cfg(),
            |_t, _r, _c| None,
        );
        assert_eq!(m.regions.len(), 1);
        assert_eq!(m.regions[0].n_missing, 1);
        assert!(m.regions[0].counts_raw.is_empty());
        assert!(m.vec_counts.is_empty());
        assert_eq!(m.n_reads, 1);
        assert_eq!(m.template_len, template.len());
        assert_eq!(m.raw_len_counts.get(&seqs[0].len()), Some(&1));
    }

    #[test]
    fn invalid_projection_is_missing_and_never_negative() {
        let left = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        let right = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        let template = format!("{left}{}{right}", "AG".repeat(6));
        let hits = find_ssr_hits_raw_v09(&template).unwrap();
        let params = MeasureParams {
            repeat_normalize: false,
            ..MeasureParams::default()
        };
        let seqs = vec![template.clone()];
        // Non-monotonic boundary map: would produce negative length if clamped
        // or stored naively; must be treated as missing.
        let bad = fake_alignment(vec![5, 4, 3, 2, 1]);
        let m = measure_locus_reference_aligned_with(
            &seqs,
            Some(&template),
            &hits,
            &params,
            &cfg(),
            |_t, _r, _c| Some(bad.clone()),
        );
        assert_eq!(m.regions.len(), 1);
        assert_eq!(m.regions[0].n_missing, 1);
        assert!(m.regions[0].counts_raw.keys().all(|&k| k >= 0));
        assert!(m.regions[0].counts_raw.is_empty());

        // Out-of-bounds read coordinate also missing.
        let oob = fake_alignment(vec![(template.len() + 1) as u32; template.len() + 1]);
        let m2 = measure_locus_reference_aligned_with(
            &seqs,
            Some(&template),
            &hits,
            &params,
            &cfg(),
            |_t, _r, _c| Some(oob.clone()),
        );
        assert_eq!(m2.regions[0].n_missing, 1);
        // Wrong t2q length also missing.
        let short = fake_alignment(vec![0]);
        let m3 = measure_locus_reference_aligned_with(
            &seqs,
            Some(&template),
            &hits,
            &params,
            &cfg(),
            |_t, _r, _c| Some(short.clone()),
        );
        assert_eq!(m3.regions[0].n_missing, 1);
    }

    #[test]
    fn pure_region_projection_is_kept_without_stage2_normalization() {
        let left = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        let right = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        // Template core is pure AGx9 (18bp, a multiple of unit 2).
        let template = format!("{left}{}{right}", "AG".repeat(9));
        let hits = vec![hit(left.len(), left.len() + 18, "AG", 2, 9)];
        let params = MeasureParams {
            repeat_normalize: true,
            ..MeasureParams::default()
        };
        // On-grid identical-length read keeps raw projection (no on->on rewrite).
        let seqs = vec![template.clone()];
        let m = measure_locus_reference_aligned(&seqs, Some(&template), &hits, &params, &cfg());
        assert_eq!(m.regions[0].counts_raw.get(&18), Some(&1));
        assert_eq!(m.regions[0].counts_adj.get(&18), Some(&1));
        assert_eq!(m.regions[0].counts.get(&18), Some(&1));
        assert_eq!(m.regions[0].counts_ext, m.regions[0].counts_raw);
    }

    #[test]
    fn compound_region_is_not_normalized() {
        let left = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        let right = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        // Compound core: GAGAx2 (8bp) adjacent to AGx3 (6bp), total 14bp.
        let template = format!("{left}{}{right}", "GAGAGAGAAGAGAG");
        let hits = vec![
            hit(left.len(), left.len() + 8, "GAGA", 4, 2),
            hit(left.len() + 8, left.len() + 14, "AG", 2, 3),
        ];
        let params = MeasureParams {
            repeat_normalize: true,
            ..MeasureParams::default()
        };
        let seqs = vec![template.clone()];
        let m = measure_locus_reference_aligned(&seqs, Some(&template), &hits, &params, &cfg());
        assert_eq!(m.regions.len(), 1);
        let rg = &m.regions[0];
        assert_eq!(rg.spec.motifs, "GAGAx2;AGx3");
        assert_eq!(rg.counts_raw.get(&14), Some(&1));
        assert_eq!(rg.counts.get(&14), Some(&1));
    }

    #[test]
    fn quality_gate_rejects_truncated_or_low_substitution_identity_alignments() {
        let left = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        let right = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        let template = format!("{left}{}{right}", "AG".repeat(6));
        let hits = vec![hit(left.len(), left.len() + 12, "AG", 2, 6)];
        let params = MeasureParams::default();
        let good_t2q = {
            let rel = left.len() + 12;
            let tlen = template.len();
            let mut v = Vec::with_capacity(tlen + 1);
            for i in 0..=tlen {
                v.push(i as u32);
            }
            let _ = rel;
            v
        };
        // Truncated read: read_len / template_len < 0.45.
        let trunc = vec![template[..10].to_string()];
        let m = measure_locus_reference_aligned_with(
            &trunc,
            Some(&template),
            &hits,
            &params,
            &cfg(),
            |_t, _r, _c| Some(fake_alignment(good_t2q.clone())),
        );
        assert_eq!(m.regions[0].n_missing, 1);
        // Low substitution identity: many mismatches relative to matches.
        let seqs = vec![template.clone()];
        let mut bad = fake_alignment(good_t2q);
        bad.matches = 10;
        bad.mismatches = 100;
        let m2 = measure_locus_reference_aligned_with(
            &seqs,
            Some(&template),
            &hits,
            &params,
            &cfg(),
            |_t, _r, _c| Some(bad.clone()),
        );
        assert_eq!(m2.regions[0].n_missing, 1);
    }

    #[test]
    fn empty_inputs_return_empty_measurement_fields() {
        let params = MeasureParams::default();
        let m = measure_locus_reference_aligned(&[], Some("ACGT"), &[], &params, &cfg());
        assert_eq!(m.n_reads, 0);
        assert_eq!(m.template_len, 4);
        assert!(m.regions.is_empty());
        assert!(m.vec_counts.is_empty());

        let seqs = vec!["ACGT".to_string()];
        let m = measure_locus_reference_aligned(&seqs, None, &[], &params, &cfg());
        assert_eq!(m.n_reads, 1);
        assert_eq!(m.template_len, 0);
        assert_eq!(m.raw_len_counts.get(&4), Some(&1));
        assert!(m.regions.is_empty());
    }
}
