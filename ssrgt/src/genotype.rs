//! Per-region mixture model, decision rules, multi-region phasing and TSV
//! output (S5).

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};

use crate::kernel::GenericBank;
use crate::model::{LocusCall, LocusMeasurement, Zygosity};

#[derive(Clone, Debug, PartialEq)]
pub struct GenotypeOpts {
    pub cand_min_frac: f64,
    pub lr_thresh: f64,
    pub dlln_thresh: Option<f64>,
    pub dlln_adj: Option<f64>,
    pub min_minor: f64,
    pub adj_minor: f64,
    pub min_minor_reads: f64,
    pub em_iter: usize,
    pub phase_conf: f64,
    pub pair_min_gap: usize,
    pub max_width: usize,
    pub modal_guard: bool,
    pub modal_margin_per_read: f64,
    /// Mode-pipeline het allele pair modal guard: snap a het allele upward to
    /// a higher-support allele within one repeat unit when the per-read
    /// log-likelihood loss is within `het_mode_margin_per_read`.
    pub het_mode_guard: bool,
    pub het_mode_margin_per_read: f64,
    /// Adjacent-allele minor-fraction threshold when the minor allele is
    /// longer than the major allele (cannot be PCR stutter of the major).
    pub adj_minor_longer: f64,
    /// Broad multi-peak het allele cluster center refinement: when a selected
    /// het allele's length cluster spans at least
    /// `broad_allele_center_min_span_units` repeat units, replace the single
    /// peak estimate with a grid-aware cluster center (on-grid: repeat-grid
    /// median, with a grid-snapped mean for deeply bimodal ladders; off-grid:
    /// support-anchored observed median, snapped to the grid when supported),
    /// then refit EM.
    pub broad_allele_center: bool,
    /// Minimum cluster span (in repeat units) for broad-allele center
    /// refinement.
    pub broad_allele_center_min_span_units: f64,
    /// Minimum fraction of locus reads a multi-region sub-region must have
    /// successfully measured to contribute to the merged genotype.
    /// Zero disables support gating (legacy behaviour).
    pub region_min_support_frac: f64,
    /// Minimum absolute measured-read support for a multi-region sub-region.
    pub region_min_support_reads: u64,
}

impl Default for GenotypeOpts {
    fn default() -> Self {
        Self {
            cand_min_frac: 0.05,
            lr_thresh: 30.0,
            dlln_thresh: Some(0.5),
            dlln_adj: Some(0.40),
            min_minor: 0.15,
            adj_minor: 0.40,
            min_minor_reads: 10.0,
            em_iter: 25,
            phase_conf: 5.0,
            pair_min_gap: 1,
            max_width: 100,
            modal_guard: true,
            modal_margin_per_read: 0.05,
            het_mode_guard: false,
            het_mode_margin_per_read: 0.10,
            adj_minor_longer: 0.40,
            broad_allele_center: false,
            broad_allele_center_min_span_units: 4.0,
            region_min_support_frac: 0.0,
            region_min_support_reads: 0,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct RegionCall {
    pub region_idx: usize,
    pub motifs: String,
    pub unit: usize,
    pub alleles: Option<Vec<i32>>,
    pub zygosity: Zygosity,
    pub n: u64,
    pub hom_ll: f64,
    pub het_ll: f64,
    pub lr: f64,
    pub minor_frac: f64,
    pub minor_reads: f64,
    pub best_hom: i32,
    pub best_het: [i32; 2],
    pub w: f64,
    pub resp: BTreeMap<i32, u8>,
    pub cand_range: Option<[i32; 2]>,
}

const CALLS_HEADER: &str = "sample\tprimer\tgenotype\tzygosity\tcoordinate\tn_reads\tn_regions\ttemplate_len\tphase_support\tregion_summary\n";

fn zygosity_str(zygosity: Zygosity) -> &'static str {
    match zygosity {
        Zygosity::Hom => "hom",
        Zygosity::Het => "het",
        Zygosity::NoCall => "no_call",
    }
}

fn trim_outliers(counts: &BTreeMap<i32, u64>) -> BTreeMap<i32, u64> {
    if counts.is_empty() {
        return BTreeMap::new();
    }
    let tot: u64 = counts.values().sum();
    let mut acc: u64 = 0;
    let mut med = *counts.keys().next().unwrap();
    for (&l, &c) in counts {
        acc += c;
        if acc as f64 >= tot as f64 / 2.0 {
            med = l;
            break;
        }
    }
    let out: BTreeMap<i32, u64> = counts
        .iter()
        .filter(|&(&l, _)| ((l as i64) - (med as i64)).abs() <= 120)
        .map(|(&l, &c)| (l, c))
        .collect();
    if out.is_empty() {
        counts.clone()
    } else {
        out
    }
}

fn logaddexp(a: f64, b: f64) -> f64 {
    if a == b {
        return a + std::f64::consts::LN_2;
    }
    let m = if a > b { a } else { b };
    if m.is_infinite() {
        return m;
    }
    m + (-(a - b).abs()).exp().ln_1p()
}

fn empty_region_call(unit: usize) -> RegionCall {
    RegionCall {
        region_idx: 0,
        motifs: String::new(),
        unit,
        alleles: None,
        zygosity: Zygosity::NoCall,
        n: 0,
        hom_ll: 0.0,
        het_ll: 0.0,
        lr: 0.0,
        minor_frac: 0.0,
        minor_reads: 0.0,
        best_hom: 0,
        best_het: [0, 0],
        w: 0.0,
        resp: BTreeMap::new(),
        cand_range: None,
    }
}

/// Per-read tie margin below which a fully out-of-panel ML/mode disagreement
/// falls back to the observed histogram mode.
const PANEL_TIE_MARGIN_PER_READ: f64 = 0.05;

/// Whether a hom modal-guard decision should fall back to the histogram mode
/// because of incomplete panel copy support.
///
/// The legacy edge-clamp rule keeps the mode when ML is inside the calibrated
/// panel copy range and the mode lies outside it. For the case where both ML
/// and mode lie outside the panel, a broad extrapolated kernel can produce
/// spurious near-ties; prefer the observed mode only when the per-read ML
/// margin is also small, avoiding overrides of well-separated long-allele
/// peaks.
fn panel_support_override(ml_in_panel: bool, mode_in_panel: bool, margin_per_read: f64) -> bool {
    (ml_in_panel && !mode_in_panel)
        || (!ml_in_panel && !mode_in_panel && margin_per_read <= PANEL_TIE_MARGIN_PER_READ)
}

/// Minimum read support (fraction of the locus' trimmed reads) required for a
/// length to anchor / bridge the observed cluster of an off-grid het allele.
const BROAD_CLUSTER_EDGE_MIN_FRAC: f64 = 0.01;
/// Absolute minimum read support for a cluster anchor/bridge length.
const BROAD_CLUSTER_EDGE_MIN_READS: u64 = 2;
/// Minimum support for trusting a grid-snapped off-grid center to be a real
/// allele; below this the observed ladder median is kept as-is.
const BROAD_CLUSTER_SNAP_MIN_READS: u64 = 4;

/// Support-weighted center of the connected observed length cluster containing
/// `allele`, or `None` when the cluster is not a broad ladder (span below
/// `min_span_units * unit`) or contains the other het allele.
///
/// On-grid selected alleles keep the repeat-grid median. If the on-grid
/// cluster is a deeply bimodal ladder (two well-separated modes with a sparse
/// valley between them), the median can fall inside the valley and flip between
/// runs; use the support-weighted mean snapped to the repeat grid instead.
///
/// Off-grid selected alleles (for example an even-step AG ladder inside an AAG
/// region) are centred on the median of the observed-length cluster anchored by
/// well-supported lengths. The result is snapped to the region's repeat grid
/// only when that grid point has real read support; otherwise the observed
/// median is kept. Low-support reads must not bridge the ladder into an
/// unrelated peak or the other het allele.
fn broad_cluster_center(
    trimmed: &BTreeMap<i32, u64>,
    allele: i32,
    other: i32,
    unit: usize,
    span: usize,
    min_span_units: f64,
) -> Option<i32> {
    if unit == 0 || !min_span_units.is_finite() || min_span_units <= 0.0 {
        return None;
    }
    let unit_i = unit as i32;
    let span_i = span as i32;
    let on_grid = |l: i32| (l - span_i).rem_euclid(unit_i) == 0;
    if on_grid(allele) {
        let keys: Vec<i32> = trimmed.keys().copied().filter(|&l| on_grid(l)).collect();
        let pos = keys.iter().position(|&l| l == allele)?;
        let (mut lo, mut hi) = (pos, pos);
        while lo > 0 && keys[lo] - keys[lo - 1] <= unit_i {
            lo -= 1;
        }
        while hi + 1 < keys.len() && keys[hi + 1] - keys[hi] <= unit_i {
            hi += 1;
        }
        let members = &keys[lo..=hi];
        if members.contains(&other) {
            return None;
        }
        let width = members.last()? - members.first()?;
        if (width as f64) < min_span_units * unit as f64 {
            return None;
        }
        let total: u64 = members.iter().map(|l| trimmed[l]).sum();
        if total == 0 {
            return None;
        }
        // Deeply bimodal ladder: two well-separated supported modes with a
        // sparse valley between them. A weighted median can land in that
        // valley; use the grid-snapped weighted mean to stay stable.
        if total >= 50 {
            let p1 = *members
                .iter()
                .max_by(|&&a, &&b| {
                    trimmed[&a]
                        .cmp(&trimmed[&b])
                        .then_with(|| b.cmp(&a))
                })
                .unwrap();
            if let Some(&p2) = members
                .iter()
                .filter(|&&l| (l - p1).abs() >= 2 * unit_i)
                .max_by(|&&a, &&b| {
                    trimmed[&a]
                        .cmp(&trimmed[&b])
                        .then_with(|| b.cmp(&a))
                })
            {
                let lo_p = p1.min(p2);
                let hi_p = p1.max(p2);
                let valley = members
                    .iter()
                    .filter(|&&l| l > lo_p && l < hi_p)
                    .map(|l| trimmed[l])
                    .min();
                if trimmed[&p2] as f64 >= 0.45 * trimmed[&p1] as f64
                    && valley
                        .map(|v| v as f64 <= 0.35 * trimmed[&p1].min(trimmed[&p2]) as f64)
                        .unwrap_or(false)
                {
                    let weighted_sum: f64 = members
                        .iter()
                        .map(|&l| l as f64 * trimmed[&l] as f64)
                        .sum();
                    let mean = weighted_sum / total as f64;
                    let k = ((mean - span_i as f64) / unit_i as f64).round_ties_even() as i32;
                    let center = span_i + k * unit_i;
                    if center != allele
                        && center != other
                        && trimmed.get(&center).copied().unwrap_or(0) == 0
                    {
                        return None;
                    }
                    return Some(center);
                }
            }
        }
        let mut acc = 0u64;
        let mut center = *members.last()?;
        for &l in members {
            acc += trimmed[&l];
            if acc.saturating_mul(2) >= total {
                center = l;
                break;
            }
        }
        if center != allele && center != other && trimmed.get(&center).copied().unwrap_or(0) == 0 {
            return None;
        }
        return Some(center);
    }

    // Off-grid selected allele: only the longer allele of the pair is a
    // slippage-ladder candidate; keep the shorter allele's point estimate.
    if allele <= other {
        return None;
    }
    let total_all: u64 = trimmed.values().sum();
    if total_all == 0 || !trimmed.contains_key(&allele) {
        return None;
    }
    let edge_min = BROAD_CLUSTER_EDGE_MIN_READS
        .max((BROAD_CLUSTER_EDGE_MIN_FRAC * total_all as f64).ceil() as u64);
    let mut anchor_keys: Vec<i32> = trimmed
        .iter()
        .filter_map(|(&l, &c)| if c >= edge_min { Some(l) } else { None })
        .collect();
    if !anchor_keys.contains(&allele) {
        anchor_keys.push(allele);
        anchor_keys.sort_unstable();
    }
    let pos = anchor_keys.iter().position(|&l| l == allele)?;
    let (mut alo, mut ahi) = (pos, pos);
    while alo > 0 && anchor_keys[alo] - anchor_keys[alo - 1] <= unit_i {
        alo -= 1;
    }
    while ahi + 1 < anchor_keys.len() && anchor_keys[ahi + 1] - anchor_keys[ahi] <= unit_i {
        ahi += 1;
    }
    let (anchor_lo, anchor_hi) = (anchor_keys[alo], anchor_keys[ahi]);
    if other >= anchor_lo && other <= anchor_hi {
        return None;
    }
    // Extend the anchored cluster by at most one repeat unit on each side to
    // include low-support ladder shoulders without chaining through sparse
    // bridges to an unrelated peak or the other het allele.
    let full_lo = anchor_lo - unit_i;
    let full_hi = anchor_hi + unit_i;
    if other >= full_lo && other <= full_hi {
        return None;
    }
    let members: Vec<i32> = trimmed
        .keys()
        .copied()
        .filter(|&l| l >= full_lo && l <= full_hi)
        .collect();
    let width = members.last()? - members.first()?;
    if (width as f64) < min_span_units * unit as f64 {
        return None;
    }
    let total: u64 = members.iter().map(|l| trimmed[l]).sum();
    if total == 0 {
        return None;
    }
    let mut acc = 0u64;
    let mut median = *members.last()?;
    for &l in &members {
        acc += trimmed[&l];
        if acc.saturating_mul(2) >= total {
            median = l;
            break;
        }
    }
    // Snap to the repeat grid (ties round upward) only if the grid point has
    // real support; otherwise keep the observed ladder median.
    let k = ((median - span_i) as f64 / unit_i as f64 + 0.5).floor() as i32;
    let center = span_i + k * unit_i;
    if center != other
        && center >= full_lo
        && center <= full_hi
        && trimmed.get(&center).copied().unwrap_or(0)
            >= BROAD_CLUSTER_SNAP_MIN_READS.max(edge_min)
    {
        Some(center)
    } else if median != other {
        Some(median)
    } else {
        None
    }
}

pub fn call_region(
    counts: &BTreeMap<i32, u64>,
    unit: usize,
    span: usize,
    bank: &GenericBank,
    opts: &GenotypeOpts,
) -> RegionCall {
    let trimmed = trim_outliers(counts);
    if trimmed.is_empty() {
        return empty_region_call(unit);
    }

    let obs: Vec<i32> = trimmed.keys().copied().collect();
    let obs_f64: Vec<f64> = obs.iter().map(|&l| l as f64).collect();
    let cnt: Vec<f64> = trimmed.values().map(|&c| c as f64).collect();
    let n: f64 = cnt.iter().sum();
    let min_l = *obs.first().unwrap();
    let max_l = *obs.last().unwrap();

    let all_cands: Vec<i32> = if (max_l as i64 - min_l as i64) <= opts.max_width as i64 {
        (min_l..=max_l).collect()
    } else {
        obs.clone()
    };
    let support = trimmed.clone();

    // cand_mode='support'
    let min_support = 2.0f64.max(opts.cand_min_frac * n);
    let mut cands: Vec<i32> = all_cands
        .iter()
        .copied()
        .filter(|a| (support.get(a).copied().unwrap_or(0) as f64) >= min_support)
        .collect();
    if cands.is_empty() {
        cands = all_cands;
    }

    let log_p = bank.kernel_matrix(unit, &obs_f64, &cands);
    let c_count = cands.len();

    let mut hom_ll = vec![0.0f64; c_count];
    for (i, &ci) in cnt.iter().enumerate() {
        for (j, &lp) in log_p[i].iter().enumerate() {
            hom_ll[j] += ci * lp;
        }
    }
    let mut ibest_hom = 0usize;
    for j in 1..c_count {
        if hom_ll[j] > hom_ll[ibest_hom] {
            ibest_hom = j;
        }
    }
    let best_hom_ll = hom_ll[ibest_hom];
    let best_hom_a = cands[ibest_hom];

    // Hom-region modal fallback guard. The observed histogram mode over
    // the candidate set is the highest-support allele; ties prefer higher hom
    // LL, then the smaller allele. If the ML best-hom allele differs from the
    // mode, fall back to the mode when either:
    //   * panel_support_override: either candidate lies outside the panel copy
    //     support (its kernel is clamped/extrapolated rather than calibrated),
    //     or
    //   * the per-read ML log-likelihood margin over the mode is <= threshold.
    // Het calling (decision and allele pair) is unchanged.
    let mut imode = 0usize;
    for j in 1..c_count {
        let sj = support.get(&cands[j]).copied().unwrap_or(0);
        let si = support.get(&cands[imode]).copied().unwrap_or(0);
        if sj > si
            || (sj == si
                && (hom_ll[j] > hom_ll[imode]
                    || (hom_ll[j] == hom_ll[imode] && cands[j] < cands[imode])))
        {
            imode = j;
        }
    }
    let mode_a = cands[imode];
    let modal_trigger = if opts.modal_guard && mode_a != best_hom_a {
        let modal_margin = (best_hom_ll - hom_ll[imode]).max(0.0);
        let ml_in_panel = bank.allele_in_panel(unit, best_hom_a);
        let mode_in_panel = bank.allele_in_panel(unit, mode_a);
        let margin_per_read = modal_margin / n;
        panel_support_override(ml_in_panel, mode_in_panel, margin_per_read)
            || margin_per_read <= opts.modal_margin_per_read
    } else {
        false
    };

    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for i in 0..c_count {
        for j in (i + opts.pair_min_gap)..c_count {
            pairs.push((i, j));
        }
    }

    if pairs.is_empty() {
        let called_hom = if modal_trigger { mode_a } else { best_hom_a };
        return RegionCall {
            region_idx: 0,
            motifs: String::new(),
            unit,
            alleles: Some(vec![called_hom]),
            zygosity: Zygosity::Hom,
            n: n as u64,
            hom_ll: best_hom_ll,
            het_ll: best_hom_ll,
            lr: 0.0,
            minor_frac: 0.0,
            minor_reads: 0.0,
            best_hom: best_hom_a,
            best_het: [best_hom_a, best_hom_a],
            w: 0.0,
            resp: BTreeMap::new(),
            cand_range: None,
        };
    }

    // EM for mixture weights
    let p_count = pairs.len();
    let mut w = vec![0.5f64; p_count];
    for _ in 0..opts.em_iter {
        let logw: Vec<f64> = w.iter().map(|x| x.ln()).collect();
        let log1w: Vec<f64> = w.iter().map(|x| (-*x).ln_1p()).collect();
        let mut w_new = vec![0.0f64; p_count];
        for p in 0..p_count {
            let (ia, ib) = pairs[p];
            let lw = logw[p];
            let l1w = log1w[p];
            let mut num = 0.0f64;
            for (i, &ci) in cnt.iter().enumerate() {
                let a = lw + log_p[i][ia];
                let b = l1w + log_p[i][ib];
                let lm = logaddexp(a, b);
                let r = (a - lm).exp();
                num += ci * r;
            }
            w_new[p] = (num / n).clamp(0.01, 0.99);
        }
        let mut max_abs = 0.0f64;
        for p in 0..p_count {
            let d = (w_new[p] - w[p]).abs();
            if d > max_abs {
                max_abs = d;
            }
        }
        w = w_new;
        if max_abs < 1e-5 {
            break;
        }
    }

    let logw: Vec<f64> = w.iter().map(|x| x.ln()).collect();
    let log1w: Vec<f64> = w.iter().map(|x| (-*x).ln_1p()).collect();
    let mut ll = vec![0.0f64; p_count];
    for p in 0..p_count {
        let (ia, ib) = pairs[p];
        let lw = logw[p];
        let l1w = log1w[p];
        let mut total = 0.0f64;
        for (i, &ci) in cnt.iter().enumerate() {
            let a = lw + log_p[i][ia];
            let b = l1w + log_p[i][ib];
            total += ci * logaddexp(a, b);
        }
        ll[p] = total;
    }
    let mut ip = 0usize;
    for p in 1..p_count {
        if ll[p] > ll[ip] {
            ip = p;
        }
    }
    let mut best_het_ll = ll[ip];
    let a_idx = pairs[ip].0;
    let b_idx = pairs[ip].1;
    let mut a_val = cands[a_idx];
    let mut b_val = cands[b_idx];
    let mut wb = w[ip];
    let mut snapped_pair: Option<Vec<[f64; 2]>> = None;

    // Mode-pipeline het-pair modal guard: if a selected het allele sits one
    // repeat unit below a higher-support allele (and that allele is not the
    // other member of the pair), snap it upward to the support mode when the
    // two-allele EM log-likelihood loss is within the per-read margin.
    if opts.het_mode_guard && unit > 0 && a_val != b_val {
        let support_keys: Vec<i32> = support.keys().copied().collect();
        let (mut sa, mut sb) = (a_val, b_val);
        for _ in 0..3 {
            let mut changed = false;
            for which in 0..2 {
                let x = if which == 0 { sa } else { sb };
                let other = if which == 0 { sb } else { sa };
                let mut best_m: Option<i32> = None;
                let mut best_sup = 0u64;
                let mut best_dist = usize::MAX;
                for &y in &support_keys {
                    let dist = (y - x).unsigned_abs() as usize;
                    if dist > unit {
                        continue;
                    }
                    let sy = support.get(&y).copied().unwrap_or(0);
                    if sy > best_sup || (sy == best_sup && dist < best_dist) {
                        best_sup = sy;
                        best_dist = dist;
                        best_m = Some(y);
                    }
                }
                let sx = support.get(&x).copied().unwrap_or(0);
                if let Some(m) = best_m {
                    if m != x && m != other && best_sup > sx && m > x {
                        if which == 0 {
                            sa = m;
                        } else {
                            sb = m;
                        }
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
        if sa != a_val || sb != b_val {
            let na = sa.min(sb);
            let nb = sa.max(sb);
            let pair_cands = [na, nb];
            let lp = bank.kernel_matrix(unit, &obs_f64, &pair_cands);
            let mut w2 = 0.5f64;
            for _ in 0..opts.em_iter {
                let lw = w2.ln();
                let l1w = (-w2).ln_1p();
                let mut num = 0.0f64;
                for (i, &ci) in cnt.iter().enumerate() {
                    let a = lw + lp[i][0];
                    let b = l1w + lp[i][1];
                    let lm = logaddexp(a, b);
                    let r = (a - lm).exp();
                    num += ci * r;
                }
                let wn = (num / n).clamp(0.01, 0.99);
                let d = (wn - w2).abs();
                w2 = wn;
                if d < 1e-5 {
                    break;
                }
            }
            let lw = w2.ln();
            let l1w = (-w2).ln_1p();
            let mut ll2 = 0.0f64;
            for (i, &ci) in cnt.iter().enumerate() {
                ll2 += ci * logaddexp(lw + lp[i][0], l1w + lp[i][1]);
            }
            if (best_het_ll - ll2) / n <= opts.het_mode_margin_per_read {
                a_val = na;
                b_val = nb;
                best_het_ll = ll2;
                wb = w2;
                snapped_pair = Some(lp.into_iter().map(|r| [r[0], r[1]]).collect());
            }
        }
    }

    // Broad multi-peak allele cluster center refinement. Long repeat alleles
    // produce a slippage ladder; replace the selected point estimate with the
    // grid-aware cluster center (see broad_cluster_center) when the cluster is
    // a broad ladder, then refit the pair EM.
    if opts.broad_allele_center && unit > 0 && a_val != b_val {
        let old_a = a_val;
        let old_b = b_val;
        let mut ca = a_val;
        let mut cb = b_val;
        if let Some(c) = broad_cluster_center(
            &trimmed,
            old_a,
            old_b,
            unit,
            span,
            opts.broad_allele_center_min_span_units,
        ) {
            ca = c;
        }
        if let Some(c) = broad_cluster_center(
            &trimmed,
            old_b,
            old_a,
            unit,
            span,
            opts.broad_allele_center_min_span_units,
        ) {
            cb = c;
        }
        if ca != old_a || cb != old_b {
            let na = ca.min(cb);
            let nb = ca.max(cb);
            if na != nb {
                let pair_cands = [na, nb];
                let lp = bank.kernel_matrix(unit, &obs_f64, &pair_cands);
                let mut w2 = 0.5f64;
                for _ in 0..opts.em_iter {
                    let lw = w2.ln();
                    let l1w = (-w2).ln_1p();
                    let mut num = 0.0f64;
                    for (i, &ci) in cnt.iter().enumerate() {
                        let a = lw + lp[i][0];
                        let b = l1w + lp[i][1];
                        let lm = logaddexp(a, b);
                        num += ci * (a - lm).exp();
                    }
                    let wn = (num / n).clamp(0.01, 0.99);
                    let d = (wn - w2).abs();
                    w2 = wn;
                    if d < 1e-5 {
                        break;
                    }
                }
                let lw = w2.ln();
                let l1w = (-w2).ln_1p();
                let mut ll2 = 0.0f64;
                for (i, &ci) in cnt.iter().enumerate() {
                    ll2 += ci * logaddexp(lw + lp[i][0], l1w + lp[i][1]);
                }
                a_val = na;
                b_val = nb;
                best_het_ll = ll2;
                wb = w2;
                snapped_pair = Some(lp.into_iter().map(|r| [r[0], r[1]]).collect());
            }
        }
    }

    let minor_frac = wb.min(1.0 - wb);
    let minor_reads = n * minor_frac;
    let lr = 2.0 * (best_het_ll - best_hom_ll);
    let diff = (a_val - b_val).abs();
    let is_adjacent = (diff as usize) <= unit;
    let mut minor_req = opts.min_minor;
    if is_adjacent {
        let adj_req = if (diff as usize) == unit && wb > 0.5 {
            opts.adj_minor_longer
        } else {
            opts.adj_minor
        };
        minor_req = minor_req.max(adj_req);
    }
    let mut het = lr >= opts.lr_thresh
        && minor_frac >= minor_req
        && minor_reads >= opts.min_minor_reads
        && a_val != b_val;
    if let Some(dthr) = opts.dlln_thresh {
        let t = if is_adjacent {
            opts.dlln_adj.unwrap_or(dthr)
        } else {
            dthr
        };
        het = het && (lr / (2.0 * n) >= t);
    }

    let mut resp = BTreeMap::new();
    let final_pair_lp = if let Some(lp) = &snapped_pair {
        lp.clone()
    } else {
        (0..obs.len())
            .map(|k| [log_p[k][a_idx], log_p[k][b_idx]])
            .collect()
    };
    let (alleles_out, zygosity) = if het {
        let log_wa = wb.max(1e-12).ln();
        let log_wb = (1.0 - wb).max(1e-12).ln();
        let phase_thr = opts.phase_conf.ln();
        for (k, &l) in obs.iter().enumerate() {
            let la = final_pair_lp[k][0] + log_wa;
            let lb = final_pair_lp[k][1] + log_wb;
            let dd = la - lb;
            if dd.abs() >= phase_thr {
                resp.insert(l, if dd > 0.0 { 0 } else { 1 });
            }
        }
        let mut out = vec![a_val, b_val];
        out.sort_unstable();
        (out, Zygosity::Het)
    } else {
        let called_hom = if modal_trigger { mode_a } else { best_hom_a };
        (vec![called_hom], Zygosity::Hom)
    };

    RegionCall {
        region_idx: 0,
        motifs: String::new(),
        unit,
        alleles: Some(alleles_out),
        zygosity,
        n: n as u64,
        hom_ll: best_hom_ll,
        het_ll: best_het_ll,
        lr,
        minor_frac,
        minor_reads,
        best_hom: best_hom_a,
        best_het: [a_val, b_val],
        w: wb,
        resp,
        cand_range: Some([cands[0], *cands.last().unwrap()]),
    }
}

/// Distinct repeat-unit sequences from a region's motif spec (e.g.
/// `TCTGx3` -> `TCTG`, `TAx3;TATx3` -> `TA,TAT`).
fn unit_sequence(motifs: &str) -> String {
    let mut seen = Vec::new();
    for tok in motifs.split(';') {
        let seq = tok.split_once('x').map(|(m, _)| m).unwrap_or(tok);
        if !seq.is_empty() && !seen.iter().any(|s| s == seq) {
            seen.push(seq.to_string());
        }
    }
    seen.join(",")
}

struct MergedCall {
    genotype: String,
    zygosity: Zygosity,
    alleles: Option<Vec<i32>>,
    region_summary: String,
    phase_support: u64,
}

fn merge_regions(
    region_calls: &[RegionCall],
    vec_counts: &BTreeMap<Vec<i32>, u64>,
    _opts: &GenotypeOpts,
) -> MergedCall {
    let no_call = || MergedCall {
        genotype: ".".to_string(),
        zygosity: Zygosity::NoCall,
        alleles: None,
        region_summary: String::new(),
        phase_support: 0,
    };
    if region_calls.is_empty() {
        return no_call();
    }
    let called: Vec<(usize, &RegionCall)> = region_calls
        .iter()
        .enumerate()
        .filter(|(_, rc)| rc.alleles.is_some())
        .collect();
    if called.is_empty() {
        return no_call();
    }
    let het_pos: Vec<(usize, &RegionCall)> = called
        .iter()
        .copied()
        .filter(|(_, rc)| rc.alleles.as_ref().is_some_and(|alleles| alleles.len() > 1))
        .collect();
    let mut base_sum = 0i32;
    for (_, rc) in &called {
        if let Some(alleles) = &rc.alleles {
            if alleles.len() == 1 {
                base_sum += alleles[0];
            }
        }
    }
    let summary = called
        .iter()
        .map(|(j, rc)| {
            let alleles = rc
                .alleles
                .as_ref()
                .map(|al| {
                    al.iter()
                        .map(|a| a.to_string())
                        .collect::<Vec<_>>()
                        .join("/")
                })
                .unwrap_or_default();
            format!(
                "R{j}:{alleles}:{}:unit={}",
                zygosity_str(rc.zygosity),
                unit_sequence(&rc.motifs)
            )
        })
        .collect::<Vec<_>>()
        .join(";");
    if het_pos.is_empty() {
        return MergedCall {
            genotype: base_sum.to_string(),
            zygosity: Zygosity::Hom,
            alleles: Some(vec![base_sum]),
            region_summary: summary,
            phase_support: 0,
        };
    }

    let k = het_pos.len();
    let mut combo: BTreeMap<Vec<u8>, u64> = BTreeMap::new();
    for (vec, &c) in vec_counts {
        if vec.len() != region_calls.len() {
            continue;
        }
        let mut roles = Vec::with_capacity(k);
        let mut ok = true;
        for (j, rc) in &het_pos {
            let v = vec[*j];
            if let Some(role) = rc.resp.get(&v) {
                roles.push(*role);
            } else {
                let mut alleles = rc.alleles.clone().unwrap_or_default();
                alleles.sort_unstable();
                if v == alleles[0] {
                    roles.push(0);
                } else if v == alleles[1] {
                    roles.push(1);
                } else {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            *combo.entry(roles).or_insert(0) += c;
        }
    }

    let mask_count: usize = if k > 1 { 1usize << (k - 1) } else { 1 };
    let mut best_score: i64 = -1;
    let mut best_assign: Option<(Vec<u8>, Vec<u8>)> = None;
    for mask in 0..mask_count {
        let mut r1 = vec![0u8; k];
        for (t, slot) in r1.iter_mut().enumerate().skip(1) {
            *slot = ((mask >> (t - 1)) & 1) as u8;
        }
        let r2: Vec<u8> = r1.iter().map(|x| 1u8 - *x).collect();
        let score = combo.get(&r1).copied().unwrap_or(0) + combo.get(&r2).copied().unwrap_or(0);
        if score as i64 > best_score {
            best_score = score as i64;
            best_assign = Some((r1, r2));
        }
    }
    let (r1, r2) = best_assign.expect("mask enumeration is non-empty");

    let haplotype_sum = |rr: &[u8]| -> i32 {
        let mut s = base_sum;
        for (idx, (_, rc)) in het_pos.iter().enumerate() {
            let mut alleles = rc.alleles.clone().unwrap_or_default();
            alleles.sort_unstable();
            s += alleles[rr[idx] as usize];
        }
        s
    };
    let h1 = haplotype_sum(&r1);
    let h2 = haplotype_sum(&r2);
    let (s1, s2) = if h1 <= h2 { (h1, h2) } else { (h2, h1) };
    let alleles = if s1 == s2 { vec![s1] } else { vec![s1, s2] };
    let zygosity = if alleles.len() == 2 {
        Zygosity::Het
    } else {
        Zygosity::Hom
    };
    let genotype = alleles
        .iter()
        .map(|a| a.to_string())
        .collect::<Vec<_>>()
        .join("/");
    MergedCall {
        genotype,
        zygosity,
        alleles: Some(alleles),
        region_summary: summary,
        phase_support: best_score as u64,
    }
}

pub fn genotype_locus(
    rec: &LocusMeasurement,
    bank: &GenericBank,
    opts: &GenotypeOpts,
) -> LocusCall {
    if !rec.regions.is_empty() {
        let multi_region = rec.regions.len() > 1;
        let min_support = if multi_region {
            let frac = (rec.n_reads as f64 * opts.region_min_support_frac).ceil() as u64;
            frac.max(opts.region_min_support_reads)
        } else {
            0
        };
        let mut region_calls = Vec::with_capacity(rec.regions.len());
        for rg in &rec.regions {
            let mut rc = call_region(&rg.counts_adj, rg.spec.unit, rg.spec.span, bank, opts);
            rc.region_idx = rg.spec.idx;
            rc.motifs = rg.spec.motifs.clone();
            rc.unit = rg.spec.unit;
            if min_support > 0 && rc.n < min_support {
                rc.alleles = None;
                rc.zygosity = Zygosity::NoCall;
            }
            region_calls.push(rc);
        }
        let merged = merge_regions(&region_calls, &rec.vec_counts, opts);
        return LocusCall {
            barcode: rec.barcode.clone(),
            primer: rec.primer.clone(),
            genotype: merged.genotype,
            zygosity: merged.zygosity,
            alleles: merged.alleles,
            region_summary: merged.region_summary,
            phase_support: merged.phase_support,
            n_reads: rec.n_reads,
            n_regions: rec.regions.len(),
            template_len: rec.template_len,
        };
    }

    let no_call = |region_summary: &str| LocusCall {
        barcode: rec.barcode.clone(),
        primer: rec.primer.clone(),
        genotype: ".".to_string(),
        zygosity: Zygosity::NoCall,
        alleles: None,
        region_summary: region_summary.to_string(),
        phase_support: 0,
        n_reads: rec.n_reads,
        n_regions: rec.regions.len(),
        template_len: rec.template_len,
    };
    if rec.raw_len_counts.is_empty() {
        return no_call("NO_SSR(whole):.");
    }
    let counts: BTreeMap<i32, u64> = rec
        .raw_len_counts
        .iter()
        .map(|(&l, &c)| (l as i32, c))
        .collect();
    let tot: u64 = rec.raw_len_counts.values().sum();
    let mut acc: u64 = 0;
    let mut medlen = *rec.raw_len_counts.keys().next().unwrap();
    for (&l, &c) in &rec.raw_len_counts {
        acc += c;
        if acc as f64 >= tot as f64 / 2.0 {
            medlen = l;
            break;
        }
    }
    let rc = call_region(&counts, 3, medlen, bank, opts);
    let zygosity = rc.zygosity;
    let Some(alleles) = rc.alleles else {
        return no_call("NO_SSR(whole):.");
    };
    let joined = alleles
        .iter()
        .map(|a| a.to_string())
        .collect::<Vec<_>>()
        .join("/");
    let region_summary = format!("NO_SSR(whole):{joined}:{}", zygosity_str(zygosity));
    LocusCall {
        barcode: rec.barcode.clone(),
        primer: rec.primer.clone(),
        genotype: joined,
        zygosity,
        alleles: Some(alleles),
        region_summary,
        phase_support: 0,
        n_reads: rec.n_reads,
        n_regions: rec.regions.len(),
        template_len: rec.template_len,
    }
}

fn tsv_field(field: &str) -> String {
    if field
        .bytes()
        .any(|b| matches!(b, b'\t' | b'"' | b'\r' | b'\n'))
    {
        format!("\"{}\"", field.replace('"', "\"\""))
    } else {
        field.to_string()
    }
}

pub fn write_calls_tsv(
    path: &Path,
    calls: &[LocusCall],
    measurements: &[LocusMeasurement],
) -> Result<()> {
    let mut sorted: Vec<&LocusCall> = calls.iter().collect();
    sorted.sort_by(|a, b| {
        (a.barcode.as_str(), a.primer.as_str()).cmp(&(b.barcode.as_str(), b.primer.as_str()))
    });

    let mut by_key: HashMap<(&str, &str), &LocusMeasurement> = HashMap::new();
    for m in measurements {
        by_key.insert((m.barcode.as_str(), m.primer.as_str()), m);
    }

    let file = File::create(path).with_context(|| format!("create {}", path.display()))?;
    let mut writer = BufWriter::new(file);
    writer
        .write_all(CALLS_HEADER.as_bytes())
        .with_context(|| format!("write {}", path.display()))?;

    for call in sorted {
        let rec = by_key
            .get(&(call.barcode.as_str(), call.primer.as_str()))
            .copied();
        let (n_reads, n_regions, template_len) = match rec {
            Some(m) => (
                m.n_reads.to_string(),
                m.regions.len().to_string(),
                m.template_len.to_string(),
            ),
            None => ("0".to_string(), "0".to_string(), String::new()),
        };
        let phase_support = call.phase_support.to_string();
        let fields = [
            call.barcode.as_str(),
            call.primer.as_str(),
            call.genotype.as_str(),
            zygosity_str(call.zygosity),
            "ssr_region",
            n_reads.as_str(),
            n_regions.as_str(),
            template_len.as_str(),
            phase_support.as_str(),
            call.region_summary.as_str(),
        ];
        let line = fields
            .iter()
            .map(|field| tsv_field(field))
            .collect::<Vec<_>>()
            .join("\t");
        writer
            .write_all(line.as_bytes())
            .with_context(|| format!("write {}", path.display()))?;
        writer
            .write_all(b"\n")
            .with_context(|| format!("write {}", path.display()))?;
    }
    writer
        .flush()
        .with_context(|| format!("flush {}", path.display()))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{AnchorMode, RegionMeasurement, RegionSpec};
    use serde_json::Value;
    use std::fs;
    use std::path::PathBuf;

    fn fixture_path(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("fixtures")
            .join(name)
    }

    fn parse_json(name: &str) -> Value {
        let text = fs::read_to_string(fixture_path(name)).unwrap();
        serde_json::from_str(&text).unwrap()
    }

    fn parse_counts_i32(value: &Value) -> BTreeMap<i32, u64> {
        let mut out = BTreeMap::new();
        for pair in value.as_array().unwrap() {
            let pair = pair.as_array().unwrap();
            out.insert(pair[0].as_i64().unwrap() as i32, pair[1].as_u64().unwrap());
        }
        out
    }

    fn parse_counts_usize(value: &Value) -> BTreeMap<usize, u64> {
        let mut out = BTreeMap::new();
        for pair in value.as_array().unwrap() {
            let pair = pair.as_array().unwrap();
            out.insert(
                pair[0].as_u64().unwrap() as usize,
                pair[1].as_u64().unwrap(),
            );
        }
        out
    }

    fn parse_zygosity(value: &str) -> Zygosity {
        match value {
            "hom" => Zygosity::Hom,
            "het" => Zygosity::Het,
            "no_call" => Zygosity::NoCall,
            other => panic!("unknown zygosity {other}"),
        }
    }

    fn pipeline_opts() -> GenotypeOpts {
        GenotypeOpts {
            modal_guard: true,
            modal_margin_per_read: 0.01,
            het_mode_guard: true,
            adj_minor_longer: 0.25,
            dlln_adj: Some(0.39),
            ..GenotypeOpts::default()
        }
    }

    const S10_PM03_R0_RUN1: &[(i32, u64)] = &[
        (42, 1),
        (46, 1),
        (48, 3),
        (50, 14),
        (51, 1),
        (52, 30),
        (53, 3),
        (54, 55),
        (55, 1),
        (56, 6),
        (58, 3),
    ];

    const S10_PM03_R0_RUN2: &[(i32, u64)] = &[
        (42, 2),
        (44, 1),
        (46, 4),
        (48, 18),
        (49, 2),
        (50, 38),
        (51, 2),
        (52, 128),
        (53, 3),
        (54, 173),
        (55, 3),
        (56, 23),
        (57, 3),
        (58, 1),
    ];

    fn counts_from(pairs: &[(i32, u64)]) -> BTreeMap<i32, u64> {
        pairs.iter().copied().collect()
    }

    const S10_PM03_R1_RUN1: &[(i32, u64)] = &[(27, 2), (28, 116)];
    const S10_PM03_R1_RUN2: &[(i32, u64)] = &[(21, 1), (27, 5), (28, 391), (29, 4)];
    const S10_PM03_R2_RUN1: &[(i32, u64)] = &[(8, 118)];
    const S10_PM03_R2_RUN2: &[(i32, u64)] = &[(8, 398), (9, 3)];

    const S10_PM03_VEC_RUN1: &[(&str, u64)] = &[
        ("54,28,8", 55),
        ("52,28,8", 29),
        ("50,28,8", 13),
        ("56,28,8", 6),
        ("48,28,8", 3),
        ("53,28,8", 3),
        ("58,28,8", 3),
        ("42,28,8", 1),
        ("46,28,8", 1),
        ("50,27,8", 1),
        ("51,28,8", 1),
        ("52,27,8", 1),
        ("55,28,8", 1),
    ];

    const S10_PM03_VEC_RUN2: &[(&str, u64)] = &[
        ("54,28,8", 168),
        ("52,28,8", 125),
        ("50,28,8", 37),
        ("56,28,8", 22),
        ("48,28,8", 18),
        ("46,28,8", 4),
        ("53,28,8", 3),
        ("54,29,8", 3),
        ("49,28,8", 2),
        ("51,28,8", 2),
        ("52,28,9", 2),
        ("54,27,8", 2),
        ("55,28,8", 2),
        ("57,28,8", 2),
        ("42,21,8", 1),
        ("42,28,8", 1),
        ("44,28,8", 1),
        ("50,27,8", 1),
        ("52,27,8", 1),
        ("55,27,8", 1),
        ("56,28,9", 1),
        ("57,29,8", 1),
        ("58,28,8", 1),
    ];

    fn region_measurement(
        idx: usize,
        start: usize,
        end: usize,
        motifs: &str,
        unit: usize,
        counts: BTreeMap<i32, u64>,
    ) -> RegionMeasurement {
        RegionMeasurement {
            spec: RegionSpec {
                idx,
                start,
                end,
                span: end - start,
                motifs: motifs.to_string(),
                unit,
                left_anchor: String::new(),
                right_anchor: String::new(),
                left_mode: AnchorMode::Anchor,
                right_mode: AnchorMode::Anchor,
                pad_l: 0,
                pad_r: 0,
                l_start_t: 0,
                r_start_t: 0,
            },
            k_left: 0,
            k_right: 0,
            counts_adj: counts.clone(),
            counts_ext: counts.clone(),
            counts_raw: counts.clone(),
            counts: counts,
            n_missing: 0,
        }
    }

    fn s10_pm03_locus(run2: bool) -> LocusMeasurement {
        let (r0, r1, r2, vec, n_reads) = if run2 {
            (
                counts_from(S10_PM03_R0_RUN2),
                counts_from(S10_PM03_R1_RUN2),
                counts_from(S10_PM03_R2_RUN2),
                S10_PM03_VEC_RUN2,
                401,
            )
        } else {
            (
                counts_from(S10_PM03_R0_RUN1),
                counts_from(S10_PM03_R1_RUN1),
                counts_from(S10_PM03_R2_RUN1),
                S10_PM03_VEC_RUN1,
                118,
            )
        };
        let mut vec_counts = BTreeMap::new();
        for (key, count) in vec {
            let k: Vec<i32> = key.split(',').map(|x| x.parse().unwrap()).collect();
            vec_counts.insert(k, *count);
        }
        LocusMeasurement {
            barcode: if run2 {
                "Adaptor-barcode211-0".to_string()
            } else {
                "Adaptor-barcode259-2".to_string()
            },
            primer: "PM03".to_string(),
            n_reads,
            template_len: 279,
            raw_len_counts: BTreeMap::new(),
            regions: vec![
                region_measurement(0, 47, 89, "TCx21", 2, r0),
                region_measurement(1, 120, 141, "GCTx3;AGCCCCx2", 3, r1),
                region_measurement(2, 239, 251, "GCATx3", 4, r2),
            ],
            vec_counts,
        }
    }

    fn parse_anchor_mode(value: &str) -> AnchorMode {
        match value {
            "anchor" => AnchorMode::Anchor,
            "prefix" => AnchorMode::Prefix,
            "suffix" => AnchorMode::Suffix,
            other => panic!("unknown anchor mode {other}"),
        }
    }

    fn parse_alleles(value: &Value) -> Option<Vec<i32>> {
        if value.is_null() {
            None
        } else {
            Some(
                value
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|v| v.as_i64().unwrap() as i32)
                    .collect(),
            )
        }
    }

    fn assert_close(actual: f64, expected: f64, ctx: &str) {
        let diff = (actual - expected).abs();
        let tol = 1e-9 * expected.abs().max(1.0);
        assert!(
            diff <= tol,
            "{ctx}: actual={actual} expected={expected} diff={diff} tol={tol}"
        );
    }

    fn parse_region(rg: &Value) -> RegionMeasurement {
        let spec = &rg["spec"];
        let region_spec = RegionSpec {
            idx: spec["idx"].as_u64().unwrap() as usize,
            start: spec["start"].as_u64().unwrap() as usize,
            end: spec["end"].as_u64().unwrap() as usize,
            span: spec["span"].as_u64().unwrap() as usize,
            motifs: spec["motifs"].as_str().unwrap().to_string(),
            unit: spec["unit"].as_u64().unwrap() as usize,
            left_anchor: spec["left_anchor"].as_str().unwrap().to_string(),
            right_anchor: spec["right_anchor"].as_str().unwrap().to_string(),
            left_mode: parse_anchor_mode(spec["left_mode"].as_str().unwrap()),
            right_mode: parse_anchor_mode(spec["right_mode"].as_str().unwrap()),
            pad_l: spec["pad_l"].as_u64().unwrap() as usize,
            pad_r: spec["pad_r"].as_u64().unwrap() as usize,
            l_start_t: spec["l_start_t"].as_u64().unwrap() as usize,
            r_start_t: spec["r_start_t"].as_u64().unwrap() as usize,
        };
        RegionMeasurement {
            spec: region_spec,
            k_left: rg["k_left"].as_i64().unwrap() as i32,
            k_right: rg["k_right"].as_i64().unwrap() as i32,
            counts_adj: parse_counts_i32(&rg["counts_adj"]),
            counts_ext: parse_counts_i32(&rg["counts_ext"]),
            counts_raw: parse_counts_i32(&rg["counts_raw"]),
            counts: parse_counts_i32(&rg["counts"]),
            n_missing: rg["n_missing"].as_u64().unwrap(),
        }
    }

    fn parse_rec(rec: &Value) -> LocusMeasurement {
        let mut regions = Vec::new();
        if let Some(arr) = rec["regions"].as_array() {
            for rg in arr {
                regions.push(parse_region(rg));
            }
        }
        let mut vec_counts = BTreeMap::new();
        if let Some(arr) = rec["vec_counts"].as_array() {
            for entry in arr {
                let key: Vec<i32> = entry["vec"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|v| v.as_i64().unwrap() as i32)
                    .collect();
                vec_counts.insert(key, entry["count"].as_u64().unwrap());
            }
        }
        LocusMeasurement {
            barcode: rec["barcode"].as_str().unwrap().to_string(),
            primer: rec["primer"].as_str().unwrap().to_string(),
            n_reads: rec["n_reads"].as_u64().unwrap(),
            template_len: rec["template_len"].as_u64().unwrap() as usize,
            raw_len_counts: parse_counts_usize(&rec["raw_len_counts"]),
            regions,
            vec_counts,
        }
    }

    #[test]
    fn region_cases_match_python_golden() {
        let bank = GenericBank::embedded();
        // Golden fixtures were generated from the Python baseline before the
        // hom-region modal fallback guard was added.
        let opts = GenotypeOpts {
            modal_guard: false,
            ..GenotypeOpts::default()
        };
        let data = parse_json("genotype_region_cases.json");
        let cases = data.as_array().unwrap();
        assert!(!cases.is_empty());

        for case in cases {
            let name = case["name"].as_str().unwrap();
            let counts = parse_counts_i32(&case["counts"]);
            let unit = case["unit"].as_u64().unwrap() as usize;
            let span = case["span"].as_u64().unwrap() as usize;
            let rc = call_region(&counts, unit, span, &bank, &opts);
            let exp = &case["expected"];

            assert_eq!(rc.region_idx, 0, "{name}: region_idx");
            assert_eq!(rc.motifs, "", "{name}: motifs");
            assert_eq!(rc.unit, unit, "{name}: unit");
            assert_eq!(
                rc.alleles,
                parse_alleles(&exp["alleles"]),
                "{name}: alleles"
            );
            assert_eq!(
                rc.zygosity,
                parse_zygosity(exp["zygosity"].as_str().unwrap()),
                "{name}: zygosity"
            );
            assert_eq!(rc.n, exp["n"].as_u64().unwrap(), "{name}: n");
            assert_eq!(
                rc.best_hom,
                exp["best_hom"].as_i64().unwrap() as i32,
                "{name}: best_hom"
            );
            let bh = exp["best_het"].as_array().unwrap();
            assert_eq!(
                rc.best_het,
                [
                    bh[0].as_i64().unwrap() as i32,
                    bh[1].as_i64().unwrap() as i32
                ],
                "{name}: best_het"
            );

            let mut exp_resp = BTreeMap::new();
            for entry in exp["resp"].as_array().unwrap() {
                let entry = entry.as_array().unwrap();
                exp_resp.insert(
                    entry[0].as_i64().unwrap() as i32,
                    entry[1].as_u64().unwrap() as u8,
                );
            }
            assert_eq!(rc.resp, exp_resp, "{name}: resp");

            let exp_cand = if exp["cand_range"].is_null() {
                None
            } else {
                let cr = exp["cand_range"].as_array().unwrap();
                Some([
                    cr[0].as_i64().unwrap() as i32,
                    cr[1].as_i64().unwrap() as i32,
                ])
            };
            assert_eq!(rc.cand_range, exp_cand, "{name}: cand_range");

            assert_close(
                rc.hom_ll,
                exp["hom_ll"].as_f64().unwrap(),
                &format!("{name}: hom_ll"),
            );
            assert_close(
                rc.het_ll,
                exp["het_ll"].as_f64().unwrap(),
                &format!("{name}: het_ll"),
            );
            assert_close(rc.lr, exp["lr"].as_f64().unwrap(), &format!("{name}: lr"));
            assert_close(
                rc.minor_frac,
                exp["minor_frac"].as_f64().unwrap(),
                &format!("{name}: minor_frac"),
            );
            assert_close(
                rc.minor_reads,
                exp["minor_reads"].as_f64().unwrap(),
                &format!("{name}: minor_reads"),
            );
            assert_close(rc.w, exp["w"].as_f64().unwrap(), &format!("{name}: w"));
        }
    }

    #[test]
    fn het_mode_guard_snaps_shifted_het_allele_to_support_mode() {
        let bank = GenericBank::embedded();
        // 20261208 Adaptor-barcode266-2 (S17) PM01F R1 (unit=2, span=54):
        // ML pair is 34/50 while the histogram mode at the upper allele is 52.
        let counts = BTreeMap::from([
            (16, 1u64),
            (28, 1),
            (30, 2),
            (31, 1),
            (32, 17),
            (33, 5),
            (34, 42),
            (35, 2),
            (40, 1),
            (46, 5),
            (48, 10),
            (49, 3),
            (50, 33),
            (51, 1),
            (52, 36),
            (53, 1),
            (54, 9),
            (56, 1),
        ]);
        let off = GenotypeOpts::default();
        let rc = call_region(&counts, 2, 54, &bank, &off);
        assert_eq!(rc.zygosity, Zygosity::Het);
        assert_eq!(rc.alleles, Some(vec![34, 50]));

        let on = GenotypeOpts {
            het_mode_guard: true,
            het_mode_margin_per_read: 0.10,
            ..GenotypeOpts::default()
        };
        let rc = call_region(&counts, 2, 54, &bank, &on);
        assert_eq!(rc.zygosity, Zygosity::Het);
        assert_eq!(rc.alleles, Some(vec![34, 52]));
    }

    #[test]
    fn broad_allele_center_handles_off_grid_ladders_and_low_support_bridges() {
        let bank = GenericBank::embedded();
        let on = GenotypeOpts {
            modal_margin_per_read: 0.01,
            het_mode_guard: true,
            het_mode_margin_per_read: 0.10,
            dlln_adj: Some(0.39),
            adj_minor_longer: 0.25,
            broad_allele_center: true,
            broad_allele_center_min_span_units: 4.0,
            ..GenotypeOpts::default()
        };
        // S14 PM31 R0 (unit=3, span=6): even-step AG ladder in an AAG region;
        // selected 50 (off-grid) vs 48 must both center on 48.
        let s14_run1 = BTreeMap::from([
            (6, 7u64), (18, 2), (19, 1), (20, 2), (21, 1), (22, 22), (23, 1),
            (24, 61), (26, 9), (28, 1), (41, 1), (42, 2), (44, 5), (45, 1),
            (46, 22), (47, 3), (48, 34), (49, 4), (50, 37), (51, 3), (52, 9),
            (54, 1),
        ]);
        let s14_run2 = BTreeMap::from([
            (0, 1u64), (6, 10), (7, 2), (16, 1), (18, 3), (20, 29), (21, 3),
            (22, 57), (23, 2), (24, 176), (26, 23), (28, 2), (32, 1), (35, 1),
            (38, 3), (40, 1), (42, 10), (43, 1), (44, 24), (45, 1), (46, 55),
            (47, 3), (48, 103), (49, 6), (50, 95), (51, 2), (52, 10), (53, 1),
            (54, 1),
        ]);
        for (counts, expect) in [(&s14_run1, vec![24, 48]), (&s14_run2, vec![24, 48])] {
            let rc = call_region(counts, 3, 6, &bank, &on);
            assert_eq!(rc.zygosity, Zygosity::Het);
            assert_eq!(rc.alleles, Some(expect));
        }
        // S16 PM31 R0 (unit=3, span=6): selected off-grid 44/46 -> 44 both.
        let s16_run1 = BTreeMap::from([
            (6, 5u64), (20, 1), (22, 3), (23, 1), (24, 17), (25, 1), (26, 63),
            (27, 1), (28, 5), (38, 2), (40, 3), (41, 2), (42, 14), (43, 1),
            (44, 36), (45, 3), (46, 27), (48, 6), (49, 1), (50, 3),
        ]);
        let s16_run2 = BTreeMap::from([
            (6, 2u64), (18, 2), (20, 5), (22, 17), (23, 2), (24, 57), (25, 2),
            (26, 121), (27, 1), (28, 4), (38, 5), (39, 2), (40, 14), (41, 1),
            (42, 41), (43, 2), (44, 53), (45, 2), (46, 78), (47, 2), (48, 8),
            (50, 1),
        ]);
        for (counts, expect) in [(&s16_run1, vec![26, 44]), (&s16_run2, vec![26, 44])] {
            let rc = call_region(counts, 3, 6, &bank, &on);
            assert_eq!(rc.zygosity, Zygosity::Het);
            assert_eq!(rc.alleles, Some(expect));
        }
        // S21 PM22 R1 (unit=2, span=46): off-grid 35 -> 36; low-support chains
        // must not merge the short allele 23 into the long ladder.
        let s21_run1 = BTreeMap::from([
            (6, 1u64), (21, 1), (23, 147), (24, 2), (26, 1), (30, 1), (31, 1),
            (32, 2), (33, 4), (34, 10), (35, 12), (36, 17), (37, 9), (38, 1),
            (39, 2),
        ]);
        let s21_run2 = BTreeMap::from([
            (6, 1u64), (10, 1), (12, 1), (21, 1), (22, 1), (23, 506), (24, 4),
            (25, 2), (27, 1), (29, 1), (30, 3), (31, 6), (32, 11), (33, 21),
            (34, 24), (35, 48), (36, 43), (37, 26), (38, 4), (39, 7), (40, 2),
            (41, 1), (42, 1), (46, 1),
        ]);
        for (counts, expect) in [(&s21_run1, vec![23, 36]), (&s21_run2, vec![23, 36])] {
            let rc = call_region(counts, 2, 46, &bank, &on);
            assert_eq!(rc.zygosity, Zygosity::Het);
            assert_eq!(rc.alleles, Some(expect));
        }
        // S04 PM09 R3 (unit=2, span=64): bimodal deep-valley ladder centers on 28
        // in both runs.
        let s04_run1 = BTreeMap::from([
            (13, 2u64), (15, 72), (17, 1), (20, 1), (22, 4), (23, 1), (24, 18),
            (26, 84), (27, 2), (28, 8), (30, 22), (32, 74), (34, 7), (36, 1),
            (38, 1), (40, 1), (42, 2), (44, 3),
        ]);
        let s04_run2 = BTreeMap::from([
            (13, 2u64), (15, 81), (17, 1), (20, 1), (21, 1), (22, 3), (24, 21),
            (26, 94), (27, 2), (28, 19), (29, 1), (30, 19), (32, 69), (34, 3),
            (40, 1), (42, 4), (44, 3),
        ]);
        for (counts, expect) in [(&s04_run1, vec![15, 28]), (&s04_run2, vec![15, 28])] {
            let rc = call_region(counts, 2, 64, &bank, &on);
            assert_eq!(rc.zygosity, Zygosity::Het);
            assert_eq!(rc.alleles, Some(expect));
        }
    }

    #[test]
    fn broad_allele_center_uses_repeat_grid_cluster_center() {
        let bank = GenericBank::embedded();
        // S19 PM05 R1 (unit=2, span=26): 1208 and 1213 both call the short
        // allele 20 and a broad long-AG slippage ladder. The cluster median
        // on the repeat grid is 50 in both runs, replacing the support-mode
        // upward snap to 52 in the 1213 run.
        let run1 = BTreeMap::from([
            (18, 7u64),
            (20, 128),
            (22, 1),
            (26, 1),
            (40, 1),
            (44, 3),
            (46, 5),
            (47, 1),
            (48, 19),
            (50, 43),
            (51, 4),
            (52, 44),
            (54, 7),
        ]);
        let run2 = BTreeMap::from([
            (18, 10u64),
            (20, 289),
            (21, 1),
            (22, 2),
            (26, 2),
            (42, 3),
            (44, 7),
            (46, 12),
            (47, 1),
            (48, 31),
            (49, 1),
            (50, 63),
            (51, 2),
            (52, 107),
            (53, 1),
            (54, 5),
        ]);
        let on = GenotypeOpts {
            modal_margin_per_read: 0.01,
            het_mode_guard: true,
            het_mode_margin_per_read: 0.10,
            dlln_adj: Some(0.39),
            adj_minor_longer: 0.25,
            broad_allele_center: true,
            broad_allele_center_min_span_units: 4.0,
            ..GenotypeOpts::default()
        };
        let rc1 = call_region(&run1, 2, 26, &bank, &on);
        assert_eq!(rc1.zygosity, Zygosity::Het);
        assert_eq!(rc1.alleles, Some(vec![20, 50]));
        let rc2 = call_region(&run2, 2, 26, &bank, &on);
        assert_eq!(rc2.zygosity, Zygosity::Het);
        assert_eq!(rc2.alleles, Some(vec![20, 50]));

        let off = GenotypeOpts {
            broad_allele_center: false,
            ..on
        };
        let rc2_off = call_region(&run2, 2, 26, &bank, &off);
        assert_eq!(rc2_off.zygosity, Zygosity::Het);
        assert_eq!(rc2_off.alleles, Some(vec![20, 52]));
    }

    #[test]
    fn adj_minor_longer_allows_longer_adjacent_minor_allele() {
        let bank = GenericBank::embedded();
        // 20261208 Adaptor-barcode262-2 (S13) PM21F R0 (unit=2, span=6):
        // 4bp major (105) and 6bp minor (52, longer than major -> not stutter).
        let counts = BTreeMap::from([(4, 105u64), (6, 52)]);
        let off = GenotypeOpts {
            adj_minor_longer: 0.40,
            ..GenotypeOpts::default()
        };
        let rc = call_region(&counts, 2, 6, &bank, &off);
        assert_eq!(rc.alleles, Some(vec![4]));

        let on = GenotypeOpts {
            adj_minor_longer: 0.25,
            ..GenotypeOpts::default()
        };
        let rc = call_region(&counts, 2, 6, &bank, &on);
        assert_eq!(rc.zygosity, Zygosity::Het);
        assert_eq!(rc.alleles, Some(vec![4, 6]));
    }

    #[test]
    fn modal_guard_edge_clamped_falls_back_for_s01_pm01f_r1() {
        let bank = GenericBank::embedded();
        // 20261213 Adaptor-barcode201-0 PM01F R1 (unit=2, span=52):
        // ML best-hom is 50bp (copy 25, panel max); mode is 52bp (copy 26,
        // beyond panel support and clamped to the copy-25 kernel).
        let counts = BTreeMap::from([
            (8, 2u64),
            (10, 1),
            (44, 2),
            (46, 7),
            (48, 20),
            (49, 3),
            (50, 67),
            (51, 4),
            (52, 85),
            (53, 3),
            (54, 10),
        ]);
        // Adjacent-allele per-minor-read normalization now calls the balanced
        // 50/52 double peak heterozygous; raise the minor-fraction requirement
        // in this test to pin the hom-path modal guard behaviour.
        let off = GenotypeOpts {
            modal_guard: false,
            adj_minor: 0.99,
            adj_minor_longer: 0.99,
            ..GenotypeOpts::default()
        };
        let rc = call_region(&counts, 2, 52, &bank, &off);
        assert_eq!(rc.zygosity, Zygosity::Hom);
        assert_eq!(rc.best_hom, 50);
        assert_eq!(rc.alleles, Some(vec![50]));

        let on = GenotypeOpts {
            adj_minor: 0.99,
            adj_minor_longer: 0.99,
            ..GenotypeOpts::default()
        };
        assert!(on.modal_guard);
        let rc = call_region(&counts, 2, 52, &bank, &on);
        assert_eq!(rc.zygosity, Zygosity::Hom);
        assert_eq!(rc.best_hom, 50);
        assert_eq!(rc.alleles, Some(vec![52]));
    }

    #[test]
    fn modal_guard_margin_threshold_falls_back_only_within_margin() {
        let bank = GenericBank::embedded();
        // 20261213 Adaptor-barcode204-0 PM22F R0 (unit=2, span=34):
        // ML best-hom is 32bp but mode is 30bp; both are in panel support and
        // the ML margin is ~18.13 nats (~0.046 nats/read).
        let counts = BTreeMap::from([
            (20, 1u64),
            (24, 1),
            (26, 9),
            (27, 2),
            (28, 36),
            (29, 9),
            (30, 127),
            (31, 56),
            (32, 55),
            (33, 52),
            (34, 29),
            (35, 9),
            (36, 5),
            (38, 2),
            (42, 1),
            (46, 1),
            (88, 1),
            (108, 1),
        ]);
        let off = GenotypeOpts {
            modal_guard: false,
            ..GenotypeOpts::default()
        };
        let rc = call_region(&counts, 2, 34, &bank, &off);
        assert_eq!(rc.best_hom, 32);
        assert_eq!(rc.alleles, Some(vec![32]));

        let low = GenotypeOpts {
            modal_guard: true,
            modal_margin_per_read: 0.01,
            ..GenotypeOpts::default()
        };
        let rc = call_region(&counts, 2, 34, &bank, &low);
        assert_eq!(rc.alleles, Some(vec![32]));

        let default = GenotypeOpts::default();
        let rc = call_region(&counts, 2, 34, &bank, &default);
        assert_eq!(rc.alleles, Some(vec![30]));
    }

    #[test]
    fn s10_pm03_hom_54_both_runs_with_panel_edge_kernel() {
        let bank = GenericBank::embedded();
        let opts = pipeline_opts();
        for (label, pairs) in [("run1", S10_PM03_R0_RUN1), ("run2", S10_PM03_R0_RUN2)] {
            let rc = call_region(&counts_from(pairs), 2, 42, &bank, &opts);
            assert_eq!(rc.zygosity, Zygosity::Hom, "{label}");
            assert_eq!(rc.alleles, Some(vec![54]), "{label}");
        }
    }

    #[test]
    fn s10_pm03_genotype_locus_calls_consistent_90_both_runs() {
        let bank = GenericBank::embedded();
        let opts = pipeline_opts();
        for run2 in [false, true] {
            let rec = s10_pm03_locus(run2);
            let call = genotype_locus(&rec, &bank, &opts);
            let label = if run2 { "run2" } else { "run1" };
            assert_eq!(call.genotype, "90", "{label}");
            assert_eq!(call.zygosity, Zygosity::Hom, "{label}");
            assert_eq!(call.alleles, Some(vec![90]), "{label}");
        }
    }

    #[test]
    fn modal_guard_both_out_of_panel_falls_back_to_mode_s10_run2() {
        let bank = GenericBank::embedded();
        let counts = counts_from(S10_PM03_R0_RUN2);
        // With the adjacent-allele normalization S10 now calls het under the
        // pipeline options; disable het here to exercise the hom-path guard.
        let opts = GenotypeOpts {
            adj_minor: 0.99,
            adj_minor_longer: 0.99,
            ..pipeline_opts()
        };
        let rc = call_region(&counts, 2, 42, &bank, &opts);
        // Both ML best-hom (52, copy 26) and histogram mode (54, copy 27)
        // are outside panel copy bounds 3..=25.
        assert_eq!(rc.best_hom, 52);
        assert!(!bank.allele_in_panel(2, rc.best_hom));
        let mode = *counts.iter().max_by_key(|(&len, &c)| (c, len)).unwrap().0;
        assert_eq!(mode, 54);
        assert!(!bank.allele_in_panel(2, mode));
        assert_eq!(rc.zygosity, Zygosity::Hom);
        assert_eq!(rc.alleles, Some(vec![54]));
    }

    #[test]
    fn panel_support_override_covers_panel_edge_combinations() {
        // Legacy edge clamp: ML in panel, mode out of panel.
        assert!(panel_support_override(true, false, 1.0));
        // Both in panel: no panel override (margin threshold handles ties).
        assert!(!panel_support_override(true, true, 0.0));
        // Both out of panel: only override for a near-tie margin.
        assert!(panel_support_override(false, false, 0.01));
        assert!(!panel_support_override(false, false, 0.5));
        // ML out of panel, mode in panel: unchanged legacy behaviour.
        assert!(!panel_support_override(false, true, 0.0));
    }

    #[test]
    fn modal_guard_does_not_change_het_calls() {
        let bank = GenericBank::embedded();
        let counts = BTreeMap::from([(10, 60u64), (11, 1), (12, 55)]);
        let off = GenotypeOpts {
            modal_guard: false,
            ..GenotypeOpts::default()
        };
        let on = GenotypeOpts {
            modal_guard: true,
            modal_margin_per_read: 1000.0,
            ..GenotypeOpts::default()
        };
        let base = call_region(&counts, 2, 10, &bank, &off);
        let guarded = call_region(&counts, 2, 10, &bank, &on);
        assert_eq!(base.zygosity, Zygosity::Het);
        assert_eq!(guarded.zygosity, Zygosity::Het);
        assert_eq!(guarded.alleles, base.alleles);
    }

    #[test]
    fn empty_region_case_defaults() {
        let bank = GenericBank::embedded();
        let opts = GenotypeOpts::default();
        let data = parse_json("genotype_region_cases.json");
        let case = data
            .as_array()
            .unwrap()
            .iter()
            .find(|c| c["name"] == "empty_counts")
            .unwrap();
        let counts = parse_counts_i32(&case["counts"]);
        let rc = call_region(&counts, 3, 12, &bank, &opts);
        assert_eq!(rc.alleles, None);
        assert_eq!(rc.zygosity, Zygosity::NoCall);
        assert_eq!(rc.n, 0);
        assert_eq!(rc.hom_ll, 0.0);
        assert_eq!(rc.het_ll, 0.0);
        assert_eq!(rc.lr, 0.0);
        assert_eq!(rc.minor_frac, 0.0);
        assert_eq!(rc.minor_reads, 0.0);
        assert_eq!(rc.best_hom, 0);
        assert_eq!(rc.best_het, [0, 0]);
        assert_eq!(rc.w, 0.0);
        assert!(rc.resp.is_empty());
        assert_eq!(rc.cand_range, None);
    }

    #[test]
    fn locus_cases_match_python_golden() {
        let bank = GenericBank::embedded();
        // Golden fixtures were generated from the Python baseline before the
        // hom-region modal fallback guard was added.
        let opts = GenotypeOpts {
            modal_guard: false,
            ..GenotypeOpts::default()
        };
        let data = parse_json("genotype_locus_cases.json");
        let cases = data.as_array().unwrap();
        assert!(!cases.is_empty());

        for case in cases {
            let name = case["name"].as_str().unwrap();
            let rec = parse_rec(&case["rec"]);
            let call = genotype_locus(&rec, &bank, &opts);
            let exp = &case["expected"];

            assert_eq!(call.barcode, rec.barcode, "{name}: barcode");
            assert_eq!(call.primer, rec.primer, "{name}: primer");
            assert_eq!(
                call.genotype,
                exp["genotype"].as_str().unwrap(),
                "{name}: genotype"
            );
            assert_eq!(
                call.zygosity,
                parse_zygosity(exp["zygosity"].as_str().unwrap()),
                "{name}: zygosity"
            );
            assert_eq!(
                call.alleles,
                parse_alleles(&exp["alleles"]),
                "{name}: alleles"
            );
            assert_eq!(
                call.region_summary,
                exp["region_summary"].as_str().unwrap(),
                "{name}: region_summary"
            );
            assert_eq!(
                call.phase_support,
                exp["phase_support"].as_u64().unwrap(),
                "{name}: phase_support"
            );
            assert_eq!(
                call.n_reads,
                exp["n_reads"].as_u64().unwrap(),
                "{name}: n_reads"
            );
            assert_eq!(
                call.n_regions,
                exp["n_regions"].as_u64().unwrap() as usize,
                "{name}: n_regions"
            );
            assert_eq!(
                call.template_len,
                exp["template_len"].as_u64().unwrap() as usize,
                "{name}: template_len"
            );
        }
    }

    #[test]
    fn write_calls_tsv_matches_golden_bytes() {
        let bank = GenericBank::embedded();
        let opts = GenotypeOpts {
            modal_guard: false,
            ..GenotypeOpts::default()
        };
        let data = parse_json("genotype_locus_cases.json");
        let mut recs = Vec::new();
        let mut calls = Vec::new();
        for case in data.as_array().unwrap() {
            let rec = parse_rec(&case["rec"]);
            let call = genotype_locus(&rec, &bank, &opts);
            recs.push(rec);
            calls.push(call);
        }

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("calls.tsv");
        write_calls_tsv(&path, &calls, &recs).unwrap();

        let actual = fs::read(&path).unwrap();
        let expected = fs::read(fixture_path("calls_expected.tsv")).unwrap();
        assert_eq!(
            String::from_utf8_lossy(&actual),
            String::from_utf8_lossy(&expected),
            "calls.tsv content mismatch"
        );
        assert_eq!(actual, expected, "calls.tsv byte mismatch");
    }

    fn empty_measurement(
        barcode: &str,
        primer: &str,
        n_reads: u64,
        template_len: usize,
        regions: Vec<RegionMeasurement>,
    ) -> LocusMeasurement {
        LocusMeasurement {
            barcode: barcode.to_string(),
            primer: primer.to_string(),
            n_reads,
            template_len,
            raw_len_counts: BTreeMap::new(),
            regions,
            vec_counts: BTreeMap::new(),
        }
    }

    fn dummy_region(idx: usize) -> RegionMeasurement {
        RegionMeasurement {
            spec: RegionSpec {
                idx,
                start: 0,
                end: 0,
                span: 0,
                motifs: String::new(),
                unit: 3,
                left_anchor: String::new(),
                right_anchor: String::new(),
                left_mode: AnchorMode::Anchor,
                right_mode: AnchorMode::Anchor,
                pad_l: 0,
                pad_r: 0,
                l_start_t: 0,
                r_start_t: 0,
            },
            k_left: 0,
            k_right: 0,
            counts_adj: BTreeMap::new(),
            counts_ext: BTreeMap::new(),
            counts_raw: BTreeMap::new(),
            counts: BTreeMap::new(),
            n_missing: 0,
        }
    }

    fn make_call(
        barcode: &str,
        primer: &str,
        genotype: &str,
        zygosity: Zygosity,
        region_summary: &str,
        phase_support: u64,
    ) -> LocusCall {
        LocusCall {
            barcode: barcode.to_string(),
            primer: primer.to_string(),
            genotype: genotype.to_string(),
            zygosity,
            alleles: None,
            region_summary: region_summary.to_string(),
            phase_support,
            n_reads: 999,
            n_regions: 99,
            template_len: 999,
        }
    }

    #[test]
    fn write_calls_tsv_sorts_and_uses_measurement_defaults() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("calls.tsv");
        let calls = vec![
            make_call("Z", "P2", ".", Zygosity::NoCall, "", 0),
            make_call("A", "P1", "16", Zygosity::Hom, "R0:16:hom", 5),
            make_call("A", "P2", "16/18", Zygosity::Het, "R0:16/18:het", 0),
        ];
        let measurements = vec![
            empty_measurement("A", "P1", 7, 99, vec![dummy_region(0)]),
            empty_measurement("A", "P2", 3, 55, Vec::new()),
        ];
        write_calls_tsv(&path, &calls, &measurements).unwrap();
        let actual = fs::read_to_string(&path).unwrap();
        let expected = concat!(
            "sample\tprimer\tgenotype\tzygosity\tcoordinate\tn_reads\tn_regions\ttemplate_len\tphase_support\tregion_summary\n",
            "A\tP1\t16\thom\tssr_region\t7\t1\t99\t5\tR0:16:hom\n",
            "A\tP2\t16/18\thet\tssr_region\t3\t0\t55\t0\tR0:16/18:het\n",
            "Z\tP2\t.\tno_call\tssr_region\t0\t0\t\t0\t\n",
        );
        assert_eq!(actual, expected);
    }

    #[test]
    fn write_calls_tsv_quotes_minimal_fields() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("calls.tsv");
        let call = make_call("A", "P", "1", Zygosity::Hom, "x\ty\"z\nw\rv", 0);
        write_calls_tsv(&path, &[call], &[]).unwrap();
        let actual = fs::read_to_string(&path).unwrap();
        let expected = concat!(
            "sample\tprimer\tgenotype\tzygosity\tcoordinate\tn_reads\tn_regions\ttemplate_len\tphase_support\tregion_summary\n",
            "A\tP\t1\thom\tssr_region\t0\t0\t\t0\t\"x\ty\"\"z\nw\rv\"\n",
        );
        assert_eq!(actual, expected);
    }

    #[test]
    fn trim_outliers_boundaries() {
        let empty: BTreeMap<i32, u64> = BTreeMap::new();
        assert_eq!(trim_outliers(&empty), empty);

        // Inclusive width boundary and median at the cumulative half point.
        let counts = BTreeMap::from([(0, 100u64), (120, 1), (121, 1)]);
        let expected = BTreeMap::from([(0, 100u64), (120, 1)]);
        assert_eq!(trim_outliers(&counts), expected);

        // Median determined by the first key where cumulative count crosses half.
        let counts = BTreeMap::from([(10, 5u64), (200, 5), (201, 5)]);
        let expected = BTreeMap::from([(200, 5u64), (201, 5)]);
        assert_eq!(trim_outliers(&counts), expected);

        // Half threshold uses float division: 3/2 = 1.5, so 1 < 1.5.
        let counts = BTreeMap::from([(0, 1u64), (300, 2)]);
        let expected = BTreeMap::from([(300, 2u64)]);
        assert_eq!(trim_outliers(&counts), expected);

        // Negative lengths use absolute distance to the median.
        let counts = BTreeMap::from([(-120, 1u64), (0, 100), (130, 1)]);
        let expected = BTreeMap::from([(-120, 1u64), (0, 100)]);
        assert_eq!(trim_outliers(&counts), expected);
    }

    fn mk_region_call(
        alleles: Option<Vec<i32>>,
        zygosity: Zygosity,
        resp: BTreeMap<i32, u8>,
    ) -> RegionCall {
        RegionCall {
            region_idx: 0,
            motifs: "ATx5".to_string(),
            unit: 2,
            alleles,
            zygosity,
            n: 0,
            hom_ll: 0.0,
            het_ll: 0.0,
            lr: 0.0,
            minor_frac: 0.0,
            minor_reads: 0.0,
            best_hom: 0,
            best_het: [0, 0],
            w: 0.0,
            resp,
            cand_range: None,
        }
    }

    #[test]
    fn merge_regions_tie_prefers_lowest_mask() {
        let opts = GenotypeOpts::default();
        let region_calls = vec![
            mk_region_call(Some(vec![10, 12]), Zygosity::Het, BTreeMap::new()),
            mk_region_call(Some(vec![20, 24]), Zygosity::Het, BTreeMap::new()),
        ];
        // mask 0 -> r1=(0,0), r2=(1,1): 6 + 0 = 6
        // mask 1 -> r1=(0,1), r2=(1,0): 4 + 2 = 6 (tie; first mask must win)
        let vec_counts = BTreeMap::from([
            (vec![10, 20], 6u64),
            (vec![10, 24], 4u64),
            (vec![12, 20], 2u64),
        ]);
        let merged = merge_regions(&region_calls, &vec_counts, &opts);
        assert_eq!(merged.genotype, "30/36");
        assert_eq!(merged.zygosity, Zygosity::Het);
        assert_eq!(merged.alleles, Some(vec![30, 36]));
        assert_eq!(merged.phase_support, 6);
    }

    #[test]
    fn merge_regions_uses_resp_then_allele_fallback() {
        let opts = GenotypeOpts::default();
        let rc0 = mk_region_call(
            Some(vec![10, 12]),
            Zygosity::Het,
            BTreeMap::from([(10, 0), (12, 1)]),
        );
        let rc1 = mk_region_call(Some(vec![20, 24]), Zygosity::Het, BTreeMap::new());
        let vec_counts = BTreeMap::from([
            (vec![10, 20], 7u64),
            (vec![12, 24], 3u64),
            (vec![12, 21], 50u64), // invalid allele for region 1
            (vec![10], 50u64),     // wrong vector length
        ]);
        let merged = merge_regions(&[rc0, rc1], &vec_counts, &opts);
        assert_eq!(merged.genotype, "30/36");
        assert_eq!(merged.zygosity, Zygosity::Het);
        assert_eq!(merged.alleles, Some(vec![30, 36]));
        assert_eq!(merged.phase_support, 10);
        assert_eq!(
            merged.region_summary,
            "R0:10/12:het:unit=AT;R1:20/24:het:unit=AT"
        );
    }
}
