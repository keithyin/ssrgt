//! Residual-driven explanation of off-grid region allele lengths.
//!
//! Some reference-anchored SSR regions have a pure single motif whose
//! measured anchor-to-anchor length can be shifted by a nearby variable
//! homopolymer (or another nearby repeat) that is not part of the region.
//! This module detects regions whose observed allele lengths contain a
//! significant off-grid residual relative to the region's repeat unit, then
//! searches nearby reference tracts and verifies at read level that the
//! tract's read-length variation matches the residual. When a candidate
//! explains the residual, the region's counts are canonicalized to the
//! nearest on-grid allele lengths and an explanation record is emitted.

use std::collections::BTreeMap;

use crate::measure::{find_best, k_for_anchor};
use crate::model::{AnchorMode, LocusMeasurement, RegionMeasurement, RegionSpec, SsrHit};
use crate::normalize;

const MARGIN: usize = 30;
const MIN_HOMOPOLYMER_LEN: usize = 3;
const MIN_SUPPORT_ABS: u64 = 5;
const MIN_SUPPORT_FRAC: f64 = 0.05;
const MIN_TOP2_COVER: f64 = 0.80;
const MIN_JOINT_FRAC: f64 = 0.50;
const MIN_AGREE_FRAC: f64 = 0.85;
const MIN_OFF_AGREE_FRAC: f64 = 0.85;
const MIN_ZERO_AGREE_FRAC: f64 = 0.80;
const MIN_TEMPLATE_PURITY: f64 = 0.98;

#[derive(Clone, Debug, PartialEq)]
pub struct ResidualExplanation {
    pub barcode: String,
    pub primer: String,
    pub region_idx: usize,
    pub motifs: String,
    pub unit: usize,
    pub span: usize,
    pub candidate_kind: String,
    pub candidate_start: usize,
    pub candidate_end: usize,
    pub candidate_motif: String,
    pub candidate_ref_len: i32,
    pub raw_counts: BTreeMap<i32, u64>,
    pub resolved_counts: BTreeMap<i32, u64>,
    pub joint_reads: u64,
    pub agree_frac: f64,
    pub off_agree_frac: f64,
    pub zero_agree_frac: f64,
}

#[derive(Clone, Debug)]
struct Candidate {
    kind: &'static str,
    start: usize,
    end: usize,
    motif: String,
    ref_len: i32,
    left_anchor: String,
    left_anchor_start: usize,
    right_anchor: String,
    right_anchor_start: usize,
    left_anchor_len: usize,
    right_anchor_len: usize,
}

#[derive(Clone, Debug)]
struct BestCandidate {
    cand: Candidate,
    joint: u64,
    agree_frac: f64,
    off_agree_frac: f64,
    zero_agree_frac: f64,
    score: f64,
}

/// Returns the single motif token `(motif, repeats)` when `motifs` contains
/// exactly one motif class and its motif length equals `unit`.
fn parse_single_motif(motifs: &str, unit: usize) -> Option<(String, usize)> {
    if motifs.contains(';') || motifs.contains(',') {
        return None;
    }
    let (motif, reps) = motifs.rsplit_once('x')?;
    if motif.is_empty() || !motif.bytes().all(|b| b.is_ascii_uppercase()) || motif.len() != unit {
        return None;
    }
    let reps: usize = reps.parse().ok()?;
    Some((motif.to_string(), reps))
}

/// A region is eligible for residual explanation only when it is a clean,
/// pure single-motif repeat whose reference span is an exact multiple of its
/// unit.
fn is_pure_single_motif_region(rg: &RegionMeasurement, template: &str) -> bool {
    let sp = &rg.spec;
    if sp.unit <= 1 || sp.span == 0 || sp.span % sp.unit != 0 {
        return false;
    }
    let Some((motif, reps)) = parse_single_motif(&sp.motifs, sp.unit) else {
        return false;
    };
    if motif.len() * reps != sp.span {
        return false;
    }
    if sp.end <= sp.start || sp.end > template.len() {
        return false;
    }
    normalize::template_region_purity(template.as_bytes(), sp.start, sp.end, &sp.motifs, sp.unit)
        >= MIN_TEMPLATE_PURITY
}

fn phase_base(span: usize, unit: usize) -> i32 {
    (span % unit) as i32
}

fn signed_residual(len: i32, unit: usize, span: usize) -> i32 {
    len - canonical_len(len, unit, span)
}

/// Nearest on-grid length `base + k*unit` to `len`. Ties prefer the grid
/// length closer to the region's reference span, then the larger length.
pub fn canonical_len(len: i32, unit: usize, span: usize) -> i32 {
    let u = unit.max(1) as i32;
    let base = phase_base(span, unit);
    let span_i = span as i32;
    let lo = len.min(base) - 2 * u;
    let hi = len.max(base) + 2 * u;
    let mut best = base;
    let mut best_key = (i32::MAX, i32::MAX, i32::MAX);
    let mut g = lo + ((base - lo).rem_euclid(u));
    while g <= hi {
        let key = ((g - len).abs(), (g - span_i).abs(), -g);
        if key < best_key {
            best_key = key;
            best = g;
        }
        g += u;
    }
    best
}

fn is_off_grid(len: i32, unit: usize, span: usize) -> bool {
    let u = unit as i32;
    (len - phase_base(span, unit)).rem_euclid(u) != 0
}

fn residual_distribution(
    counts: &BTreeMap<i32, u64>,
    unit: usize,
    span: usize,
) -> BTreeMap<i32, u64> {
    let mut out: BTreeMap<i32, u64> = BTreeMap::new();
    for (&l, &c) in counts {
        let r = signed_residual(l, unit, span);
        *out.entry(r).or_insert(0) += c;
    }
    out
}

fn significant_off_grid(
    counts: &BTreeMap<i32, u64>,
    unit: usize,
    span: usize,
) -> Option<BTreeMap<i32, u64>> {
    let res = residual_distribution(counts, unit, span);
    let total: u64 = res.values().sum();
    if total == 0 {
        return None;
    }
    let min_support = MIN_SUPPORT_ABS.max((total as f64 * MIN_SUPPORT_FRAC).ceil() as u64);
    let off: Vec<(&i32, &u64)> = res
        .iter()
        .filter(|(&r, &c)| r != 0 && c >= min_support)
        .collect();
    let on = res.get(&0).copied().unwrap_or(0);
    if off.is_empty() || on < min_support {
        return None;
    }
    // Top two residual modes must explain most measured reads.
    let mut vals: Vec<u64> = res.values().copied().collect();
    vals.sort_unstable_by(|a, b| b.cmp(a));
    let top2: u64 = vals.iter().take(2).sum();
    if (top2 as f64) / (total as f64) < MIN_TOP2_COVER {
        return None;
    }
    Some(res)
}

fn collect_candidates(
    template: &str,
    rg: &RegionMeasurement,
    raw_hits: &[SsrHit],
) -> Vec<Candidate> {
    let tlen = template.len();
    let bytes = template.as_bytes();
    let reg_lo = rg.spec.start;
    let reg_hi = rg.spec.end;
    let win_lo = reg_lo.saturating_sub(MARGIN);
    let win_hi = (reg_hi + MARGIN).min(tlen);
    let mut out = Vec::new();

    // Homopolymer runs in the reference neighborhood.
    let mut i = 0usize;
    while i < bytes.len() {
        let b = bytes[i];
        let mut j = i + 1;
        while j < bytes.len() && bytes[j] == b {
            j += 1;
        }
        let run_len = j - i;
        if run_len >= MIN_HOMOPOLYMER_LEN && j >= win_lo && i <= win_hi {
            if let Some(c) = build_candidate(
                template,
                tlen,
                "homopolymer",
                i,
                j,
                &format!("{}x{}", b as char, run_len),
                run_len as i32,
            ) {
                out.push(c);
            }
        }
        i = j;
    }

    // Nearby reference SSR hits with a different unit (e.g. a unit-2 tract
    // next to a unit-4 region).
    for h in raw_hits {
        if h.unit == 0 || h.unit == rg.spec.unit || h.end <= h.start {
            continue;
        }
        if h.start == rg.spec.start && h.end == rg.spec.end {
            continue;
        }
        if h.end < win_lo || h.start > win_hi {
            continue;
        }
        if let Some(c) = build_candidate(
            template,
            tlen,
            "ssr_hit",
            h.start,
            h.end,
            &format!("{}x{}", h.motif, h.reps),
            (h.end - h.start) as i32,
        ) {
            out.push(c);
        }
    }
    out.sort_by(|a, b| (a.kind, a.start, a.end, &a.motif).cmp(&(b.kind, b.start, b.end, &b.motif)));
    out.dedup_by(|a, b| {
        a.kind == b.kind && a.start == b.start && a.end == b.end && a.motif == b.motif
    });
    out
}

fn build_candidate(
    template: &str,
    tlen: usize,
    kind: &'static str,
    start: usize,
    end: usize,
    motif: &str,
    ref_len: i32,
) -> Option<Candidate> {
    if start >= end || end > tlen || end <= start {
        return None;
    }
    let la_start = start.saturating_sub(24);
    let la_end = start;
    let ra_start = end;
    let ra_end = (end + 24).min(tlen);
    if la_end <= la_start || ra_end <= ra_start {
        return None;
    }
    let left_anchor = template.get(la_start..la_end)?.to_string();
    let right_anchor = template.get(ra_start..ra_end)?.to_string();
    if left_anchor.len() < 6 || right_anchor.len() < 6 {
        return None;
    }
    Some(Candidate {
        kind,
        start,
        end,
        motif: motif.to_string(),
        ref_len,
        left_anchor_len: left_anchor.len(),
        right_anchor_len: right_anchor.len(),
        left_anchor,
        right_anchor,
        left_anchor_start: la_start,
        right_anchor_start: ra_start,
    })
}

fn measure_region_read(
    read: &str,
    sp: &RegionSpec,
    k_left: i32,
    k_right: i32,
    tlen: usize,
) -> Option<i32> {
    let read_len = read.len() as i64;
    let bytes = read.as_bytes();
    let l_res: Option<i64> = if sp.left_mode == AnchorMode::Anchor {
        find_best(sp.left_anchor.as_bytes(), bytes, k_left, Some(sp.l_start_t))
            .map(|lm| lm.1 as i64 + sp.pad_l as i64)
    } else {
        let l = sp.start as i64;
        if read_len < l {
            None
        } else {
            Some(l)
        }
    };
    let Some(l) = l_res else { return None };
    let r_res: Option<i64> = if sp.right_mode == AnchorMode::Anchor {
        let expected_r = read_len - (tlen as i64 - sp.r_start_t as i64);
        let expected = if expected_r < 0 {
            0
        } else {
            expected_r as usize
        };
        find_best(sp.right_anchor.as_bytes(), bytes, k_right, Some(expected))
            .map(|rm| rm.0 as i64 - sp.pad_r as i64)
    } else {
        Some(read_len - (tlen as i64 - sp.end as i64))
    };
    let Some(r) = r_res else { return None };
    let d = r - l;
    if d < -60 || d > 3 * tlen as i64 + 300 {
        return None;
    }
    i32::try_from(d).ok()
}

fn measure_candidate_read(read: &str, cand: &Candidate, tlen: usize) -> Option<i32> {
    let read_len = read.len() as i64;
    let bytes = read.as_bytes();
    let kl = k_for_anchor(&cand.left_anchor, AnchorMode::Anchor);
    let kr = k_for_anchor(&cand.right_anchor, AnchorMode::Anchor);
    let lm = find_best(
        cand.left_anchor.as_bytes(),
        bytes,
        kl,
        Some(cand.left_anchor_start),
    )?;
    let expected_r = read_len - (tlen as i64 - cand.right_anchor_start as i64);
    let exp = expected_r.max(0) as usize;
    let rm = find_best(cand.right_anchor.as_bytes(), bytes, kr, Some(exp))?;
    let d = rm.0 as i64 - lm.1 as i64;
    if d < -60 || d > 3 * tlen as i64 + 300 {
        return None;
    }
    i32::try_from(d).ok()
}

fn evaluate_candidate(
    cand: &Candidate,
    rg: &RegionMeasurement,
    seqs: &[String],
    template: &str,
) -> Option<BestCandidate> {
    let tlen = template.len();
    let sp = &rg.spec;
    let mut joint: BTreeMap<(i32, i32), u64> = BTreeMap::new();
    let mut n_joint: u64 = 0;
    for s in seqs {
        let Some(dr) = measure_region_read(s, sp, rg.k_left, rg.k_right, tlen) else {
            continue;
        };
        let Some(dc) = measure_candidate_read(s, cand, tlen) else {
            continue;
        };
        n_joint += 1;
        *joint.entry((dr, dc)).or_insert(0) += 1;
    }
    if n_joint == 0 || (n_joint as f64) < (seqs.len() as f64 * MIN_JOINT_FRAC) {
        return None;
    }
    let _ = cand.left_anchor_len;
    let _ = cand.right_anchor_len;
    let mut agree = 0u64;
    let mut off_tot = 0u64;
    let mut off_agree = 0u64;
    let mut zero_tot = 0u64;
    let mut zero_agree = 0u64;
    for (&(dr, dc), &c) in &joint {
        let r = dr - canonical_len(dr, sp.unit, sp.span);
        let delta = dc - cand.ref_len;
        if r != 0 {
            off_tot += c;
            if delta == r {
                off_agree += c;
            }
        } else {
            zero_tot += c;
            if delta == 0 {
                zero_agree += c;
            }
        }
        if r == delta {
            agree += c;
        }
    }
    if off_tot == 0 || zero_tot == 0 {
        return None;
    }
    let agree_frac = agree as f64 / n_joint as f64;
    let off_agree_frac = off_agree as f64 / off_tot as f64;
    let zero_agree_frac = zero_agree as f64 / zero_tot as f64;
    if agree_frac < MIN_AGREE_FRAC
        || off_agree_frac < MIN_OFF_AGREE_FRAC
        || zero_agree_frac < MIN_ZERO_AGREE_FRAC
    {
        return None;
    }
    let score = agree_frac.min(off_agree_frac).min(zero_agree_frac);
    Some(BestCandidate {
        cand: cand.clone(),
        joint: n_joint,
        agree_frac,
        off_agree_frac,
        zero_agree_frac,
        score,
    })
}

fn resolve_counts(counts: &BTreeMap<i32, u64>, unit: usize, span: usize) -> BTreeMap<i32, u64> {
    let mut out: BTreeMap<i32, u64> = BTreeMap::new();
    for (&l, &c) in counts {
        let canon = canonical_len(l, unit, span);
        *out.entry(canon).or_insert(0) += c;
    }
    out
}

/// Explain and canonicalize off-grid region calls for one locus measurement.
/// The resolved counts replace `RegionMeasurement::counts_adj`; raw counts are
/// retained in `counts_raw` / `counts` and in the returned explanation.
pub fn explain_measurement(
    rec: &mut LocusMeasurement,
    seqs: &[String],
    template: &str,
    raw_hits: &[SsrHit],
) -> Vec<ResidualExplanation> {
    let mut explanations = Vec::new();
    for rg in rec.regions.iter_mut() {
        if !is_pure_single_motif_region(rg, template) {
            continue;
        }
        let Some(_res) = significant_off_grid(&rg.counts_adj, rg.spec.unit, rg.spec.span) else {
            continue;
        };
        let candidates = collect_candidates(template, rg, raw_hits);
        let mut best: Option<BestCandidate> = None;
        let mut best_key: Option<(i64, i32, i32)> = None;
        for cand in &candidates {
            let Some(ev) = evaluate_candidate(cand, rg, seqs, template) else {
                continue;
            };
            // Deterministic tie-break: higher score, then shorter candidate,
            // then earlier position.
            let key = (
                -(ev.score * 1e9) as i64,
                (cand.end - cand.start) as i32,
                cand.start as i32,
            );
            if best.is_none() || key < best_key.unwrap() {
                best = Some(ev);
                best_key = Some(key);
            }
        }
        let Some(best) = best else { continue };
        let raw_counts = rg.counts_adj.clone();
        let resolved_counts = resolve_counts(&raw_counts, rg.spec.unit, rg.spec.span);
        if resolved_counts == raw_counts
            && !raw_counts
                .keys()
                .any(|&l| is_off_grid(l, rg.spec.unit, rg.spec.span))
        {
            continue;
        }
        rg.counts_adj = resolved_counts.clone();
        explanations.push(ResidualExplanation {
            barcode: rec.barcode.clone(),
            primer: rec.primer.clone(),
            region_idx: rg.spec.idx,
            motifs: rg.spec.motifs.clone(),
            unit: rg.spec.unit,
            span: rg.spec.span,
            candidate_kind: best.cand.kind.to_string(),
            candidate_start: best.cand.start,
            candidate_end: best.cand.end,
            candidate_motif: best.cand.motif.clone(),
            candidate_ref_len: best.cand.ref_len,
            raw_counts,
            resolved_counts,
            joint_reads: best.joint,
            agree_frac: best.agree_frac,
            off_agree_frac: best.off_agree_frac,
            zero_agree_frac: best.zero_agree_frac,
        });
    }
    explanations
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical_len_snaps_boundary_residuals() {
        assert_eq!(canonical_len(7, 4, 8), 8);
        assert_eq!(canonical_len(8, 4, 8), 8);
        assert_eq!(canonical_len(9, 4, 8), 8);
        assert_eq!(canonical_len(6, 4, 8), 8);
    }

    #[test]
    fn parses_only_single_motif_regions() {
        assert_eq!(parse_single_motif("TTTAx2", 4), Some(("TTTA".into(), 2)));
        assert!(parse_single_motif("TTTAx2;GTAAx2", 4).is_none());
        assert!(parse_single_motif("TTTAx2", 2).is_none());
    }

    #[test]
    fn residual_distribution_separates_grid_and_offgrid() {
        let mut c = BTreeMap::new();
        c.insert(7, 177u64);
        c.insert(8, 153u64);
        let res = residual_distribution(&c, 4, 8);
        assert_eq!(res.get(&0), Some(&153));
        assert_eq!(res.get(&-1), Some(&177));
        assert!(significant_off_grid(&c, 4, 8).is_some());
    }
}
