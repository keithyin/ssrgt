//! Region specification and anchor-based length measurement (S3).

use std::collections::{BTreeMap, HashSet};

use rsedlib::param::{AlignMode, AlignTask, EdlibAlignParam};

use crate::model::{AnchorMode, LocusMeasurement, RegionMeasurement, RegionSpec, SsrHit};
use crate::normalize::{self, NormalizeConfig};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MeasureParams {
    pub merge_gap: usize,
    pub anchor_len: usize,
    pub min_anchor: usize,
    pub min_ssr_len: usize,
    pub pad: usize,
    /// Stage-2 read-level repeat boundary normalization (default on).
    pub repeat_normalize: bool,
    /// `reference_aligned` only: emit each resolved SSR hit as an independent
    /// region even when hits touch or overlap, instead of merging them into a
    /// compound region (default off).
    pub split_ssr_regions: bool,
    /// `reference_aligned` + `split_ssr_regions` only: emit a canonical
    /// non-overlapping pure-motif tiling of each SSR hit group instead of
    /// independent overlapping hit intervals (default off).
    pub disjoint_ssr_regions: bool,
    pub normalize_cfg: NormalizeConfig,
}

impl Default for MeasureParams {
    fn default() -> Self {
        Self {
            merge_gap: 12,
            anchor_len: 24,
            min_anchor: 8,
            min_ssr_len: 4,
            pad: 6,
            repeat_normalize: true,
            split_ssr_regions: false,
            disjoint_ssr_regions: false,
            normalize_cfg: NormalizeConfig::default(),
        }
    }
}

struct RegionCore {
    start: usize,
    end: usize,
    motifs: String,
    unit: usize,
}

fn template_slice(template: &str, start: usize, end: usize) -> String {
    let len = template.len();
    let s = start.min(len);
    let e = end.min(len);
    if s >= e {
        return String::new();
    }
    template.get(s..e).unwrap_or("").to_string()
}

pub fn build_region_specs(
    template: &str,
    hits: &[SsrHit],
    params: &MeasureParams,
) -> Vec<RegionSpec> {
    let mut hs: Vec<&SsrHit> = hits
        .iter()
        .filter(|h| h.end.saturating_sub(h.start) >= params.min_ssr_len)
        .collect();
    if hs.is_empty() {
        return Vec::new();
    }
    hs.sort_by(|a, b| {
        a.start
            .cmp(&b.start)
            .then_with(|| b.end.cmp(&a.end))
            .then_with(|| a.unit.cmp(&b.unit))
    });

    let mut groups: Vec<Vec<&SsrHit>> = Vec::new();
    let mut cur: Vec<&SsrHit> = vec![hs[0]];
    let mut cur_e = hs[0].end;
    for r in &hs[1..] {
        if r.start <= cur_e.saturating_add(params.merge_gap) {
            cur.push(r);
            cur_e = cur_e.max(r.end);
        } else {
            groups.push(cur);
            cur = vec![r];
            cur_e = r.end;
        }
    }
    groups.push(cur);

    let mut regions: Vec<RegionCore> = Vec::with_capacity(groups.len());
    for g in &groups {
        let s = g.iter().map(|r| r.start).min().unwrap_or(0);
        let e = g.iter().map(|r| r.end).max().unwrap_or(0);
        let unit = g.iter().map(|r| r.unit).min().unwrap_or(0);
        let mut sorted: Vec<&SsrHit> = g.clone();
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
        regions.push(RegionCore {
            start: s,
            end: e,
            motifs: motifs.join(";"),
            unit,
        });
    }

    finalize_region_specs(
        template,
        &regions
            .iter()
            .map(|rg| (rg.start, rg.end, rg.motifs.clone(), rg.unit, false))
            .collect::<Vec<_>>(),
        params,
    )
    .0
}

/// Resolve raw v09 hits into canonical repeat tracts.
///
/// Raw hits of the same repeat period that overlap (including rotation
/// shifts) are collapsed into one periodic tract, retaining the maximal-length
/// phase candidates. Different-period tracts are then processed left to right:
/// each tract picks the earliest phase that does not overlap already selected
/// tracts if such a phase exists (e.g. `AGx2` at 148..152 followed by
/// `TAGx2` at 152..158 instead of overlapping `AGTAGT` at 150..156);
/// otherwise the earliest maximal phase is kept and overlapping tracts become
/// a compound region later. This preserves full tract coverage while removing
/// redundant rotations and avoiding spurious right-extension from shifted
/// rotation phases.
pub fn resolve_nonoverlapping_hits(hits: &[SsrHit]) -> Vec<SsrHit> {
    let mut raw: Vec<SsrHit> = hits
        .iter()
        .filter(|h| h.unit > 0 && h.end > h.start)
        .cloned()
        .collect();
    raw.sort_by(|a, b| (a.unit, a.start, a.end, &a.motif).cmp(&(b.unit, b.start, b.end, &b.motif)));
    raw.dedup_by(|a, b| a.start == b.start && a.end == b.end && a.motif == b.motif);

    // Per-period connected tracts, each with maximal-length phase candidates.
    struct Tract {
        unit: usize,
        candidates: Vec<SsrHit>,
    }
    let mut by_unit: BTreeMap<usize, Vec<SsrHit>> = BTreeMap::new();
    for h in raw {
        by_unit.entry(h.unit).or_default().push(h);
    }
    let mut tracts: Vec<Tract> = Vec::new();
    for (unit, hs) in by_unit {
        let mut group: Vec<SsrHit> = Vec::new();
        let mut cur_e = 0usize;
        let flush = |group: &mut Vec<SsrHit>, tracts: &mut Vec<Tract>| {
            if group.is_empty() {
                return;
            }
            let max_len = group
                .iter()
                .map(|h| h.end.saturating_sub(h.start))
                .max()
                .unwrap_or(0);
            let mut candidates: Vec<SsrHit> = group
                .iter()
                .filter(|h| h.end.saturating_sub(h.start) == max_len)
                .cloned()
                .collect();
            candidates.sort_by(|a, b| (a.start, a.end, &a.motif).cmp(&(b.start, b.end, &b.motif)));
            if !candidates.is_empty() {
                tracts.push(Tract { unit, candidates });
            }
            group.clear();
        };
        for h in hs {
            if group.is_empty() || h.start <= cur_e {
                cur_e = if group.is_empty() {
                    h.end
                } else {
                    cur_e.max(h.end)
                };
                group.push(h);
            } else {
                flush(&mut group, &mut tracts);
                group.push(h.clone());
                cur_e = h.end;
            }
        }
        flush(&mut group, &mut tracts);
    }
    tracts.sort_by(|a, b| {
        let sa = a.candidates.iter().map(|h| h.start).min().unwrap_or(0);
        let sb = b.candidates.iter().map(|h| h.start).min().unwrap_or(0);
        (sa, a.unit).cmp(&(sb, b.unit))
    });

    let mut selected: Vec<SsrHit> = Vec::new();
    let mut max_selected_end = 0usize;
    for t in tracts {
        // Skip a tract whose chosen phase would be fully inside an already
        // selected interval.
        let pick = t
            .candidates
            .iter()
            .find(|h| h.start >= max_selected_end)
            .or_else(|| t.candidates.first())
            .cloned();
        let Some(h) = pick else { continue };
        let contained = selected
            .iter()
            .any(|s| s.start <= h.start && h.end <= s.end);
        if contained {
            continue;
        }
        max_selected_end = max_selected_end.max(h.end);
        selected.push(h);
    }
    selected.sort_by(|a, b| {
        (a.start, a.end, a.unit, &a.motif).cmp(&(b.start, b.end, b.unit, &b.motif))
    });
    selected
}

fn group_hits<'a>(hits: &'a [SsrHit], merge_gap: usize) -> Vec<Vec<&'a SsrHit>> {
    let mut hs: Vec<&SsrHit> = hits.iter().collect();
    hs.sort_by(|a, b| {
        a.start
            .cmp(&b.start)
            .then_with(|| b.end.cmp(&a.end))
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

fn group_to_core(g: &[&SsrHit]) -> RegionCore {
    let s = g.iter().map(|r| r.start).min().unwrap_or(0);
    let e = g.iter().map(|r| r.end).max().unwrap_or(0);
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
    RegionCore {
        start: s,
        end: e,
        motifs: motifs.join(";"),
        unit,
    }
}

/// Reference-anchored region builder using a resolved non-overlapping tiling.
///
/// Unlike [`build_region_specs`], `min_ssr_len` is applied to the final
/// compound region span *after* adjacent/overlapping hits are grouped, so a
/// short primitive repeat (e.g. unit-2 `AGx2`, 4bp) can survive when it is
/// part of a longer compound tract (`AGx2;TAGx2`, 10bp). Regions separated
/// by less than `min_anchor` bases are merged so anchor construction does not
/// silently drop either neighbour.
pub fn build_region_specs_resolved(
    template: &str,
    hits: &[SsrHit],
    params: &MeasureParams,
) -> Vec<RegionSpec> {
    let selected: Vec<SsrHit> = resolve_nonoverlapping_hits(hits);
    let mut groups = group_hits(&selected, params.merge_gap);
    // Keep a group when at least one constituent repeat reaches
    // `min_ssr_len`; this preserves short primitive repeats that are part of
    // a qualifying compound tract (e.g. AGx2 + TAGx2) while dropping groups
    // made only of isolated 2-copy 4bp hits.
    groups.retain(|g| {
        g.iter()
            .map(|h| h.end.saturating_sub(h.start))
            .max()
            .unwrap_or(0)
            >= params.min_ssr_len
    });
    if groups.is_empty() {
        return Vec::new();
    }
    let regions: Vec<RegionCore> = groups.iter().map(|g| group_to_core(g)).collect();
    let anchor_floor = params.min_anchor.min(6);
    finalize_region_specs_with_floor(
        template,
        &regions
            .iter()
            .map(|rg| (rg.start, rg.end, rg.motifs.clone(), rg.unit, false))
            .collect::<Vec<_>>(),
        params,
        anchor_floor,
    )
    .0
}

/// Build `RegionSpec`s (anchors/pads/modes) from explicit region boundaries.
/// The boolean per input region records whether it was refined by read-feedback
/// flank refinement; it is returned aligned with the emitted specs.
fn finalize_region_specs(
    template: &str,
    regions: &[(usize, usize, String, usize, bool)],
    params: &MeasureParams,
) -> (Vec<RegionSpec>, Vec<bool>) {
    finalize_region_specs_with_floor(template, regions, params, params.min_anchor)
}

/// Like [`finalize_region_specs`], but accept interior anchors at least
/// `anchor_floor` bases long while keeping pad calculations based on
/// `params.min_anchor`. Used by the reference-anchored resolved builder to
/// keep a region when a neighbouring repeat leaves a slightly short (but still
/// usable) unique interior flank, without changing legacy strategies.
fn finalize_region_specs_with_floor(
    template: &str,
    regions: &[(usize, usize, String, usize, bool)],
    params: &MeasureParams,
    anchor_floor: usize,
) -> (Vec<RegionSpec>, Vec<bool>) {
    let t_len = template.len();
    let mut specs = Vec::new();
    let mut flags = Vec::new();
    for (j, (start, end, motifs, unit, refined)) in regions.iter().enumerate() {
        let prev_e = if j > 0 { regions[j - 1].1 } else { 0 };
        let next_s = if j + 1 < regions.len() {
            regions[j + 1].0
        } else {
            t_len
        };
        let start = *start;
        let end = *end;
        let avail_l = start.saturating_sub(prev_e);
        let avail_r = next_s.saturating_sub(end);
        let pad_l = avail_l.saturating_sub(params.min_anchor).min(params.pad);
        let pad_r = avail_r.saturating_sub(params.min_anchor).min(params.pad);
        let l_end_t = start.saturating_sub(pad_l);
        let l_start_t = l_end_t.saturating_sub(params.anchor_len).max(prev_e);
        let r_start_t = end.saturating_add(pad_r);
        let r_end_t = r_start_t.saturating_add(params.anchor_len).min(next_s);
        let la = template_slice(template, l_start_t, l_end_t);
        let ra = template_slice(template, r_start_t, r_end_t);
        let mut mode_l = if la.chars().count() >= anchor_floor {
            Some(AnchorMode::Anchor)
        } else {
            None
        };
        let mut mode_r = if ra.chars().count() >= anchor_floor {
            Some(AnchorMode::Anchor)
        } else {
            None
        };
        if mode_l.is_none() && l_start_t <= 1 && l_end_t > 0 {
            mode_l = Some(AnchorMode::Prefix);
        }
        if mode_r.is_none() && r_end_t >= t_len.saturating_sub(1) && r_start_t < t_len {
            mode_r = Some(AnchorMode::Suffix);
        }
        let (Some(left_mode), Some(right_mode)) = (mode_l, mode_r) else {
            continue;
        };
        specs.push(RegionSpec {
            idx: specs.len(),
            start,
            end,
            span: end - start,
            motifs: motifs.clone(),
            unit: *unit,
            left_anchor: la,
            right_anchor: ra,
            left_mode,
            right_mode,
            pad_l,
            pad_r,
            l_start_t,
            r_start_t,
        });
        flags.push(*refined);
    }
    (specs, flags)
}

/// Read-feedback flank refinement for `template_ssr` regions, mirroring the
/// `cluster_consensus` algorithm through the shared
/// [`normalize::refine_boundary_from_observations`] helper and the same
/// exact-length cluster observations.
fn refine_mode_specs(
    template: &str,
    specs: Vec<RegionSpec>,
    seqs: &[String],
    params: &MeasureParams,
) -> (Vec<RegionSpec>, Vec<bool>) {
    let observations_owned = crate::flank::cluster_observations(seqs);
    let observations: Vec<(&str, u64)> = observations_owned
        .iter()
        .map(|(s, w)| (s.as_str(), *w))
        .collect();
    if observations.is_empty() {
        let n = specs.len();
        return (specs, vec![false; n]);
    }
    let mut regions: Vec<(usize, usize, String, usize, bool)> = Vec::with_capacity(specs.len());
    let mut any_moved = false;
    for (i, sp) in specs.iter().enumerate() {
        let mut start = sp.start;
        let mut end = sp.end;
        let mut refined = false;
        if sp.left_mode == AnchorMode::Anchor && sp.right_mode == AnchorMode::Anchor {
            if let Some(res) = normalize::refine_boundary_from_observations(
                &sp.left_anchor,
                &sp.right_anchor,
                sp.pad_l,
                sp.pad_r,
                &sp.motifs,
                sp.unit,
                &observations,
                &params.normalize_cfg,
            ) {
                let new_start = sp.start as i64 + res.dl;
                let new_end = sp.end as i64 + res.dr;
                let prev_end = if i > 0 { specs[i - 1].end } else { 0 };
                let next_start = if i + 1 < specs.len() {
                    specs[i + 1].start
                } else {
                    template.len()
                };
                if new_start >= prev_end as i64
                    && new_end > new_start
                    && new_end <= next_start as i64
                    && (new_end as usize) <= template.len()
                {
                    if new_start as usize != sp.start || new_end as usize != sp.end {
                        start = new_start as usize;
                        end = new_end as usize;
                        refined = true;
                        any_moved = true;
                    } else if res.boundary_evidence {
                        refined = true;
                    }
                }
            }
        }
        regions.push((start, end, sp.motifs.clone(), sp.unit, refined));
    }
    if any_moved {
        finalize_region_specs(template, &regions, params)
    } else {
        let flags = regions.iter().map(|r| r.4).collect();
        (specs, flags)
    }
}

pub(crate) fn find_best(
    anchor: &[u8],
    read: &[u8],
    k: i32,
    expected: Option<usize>,
) -> Option<(usize, usize, i32)> {
    if anchor.is_empty() {
        return None;
    }
    let param = EdlibAlignParam::new(k, AlignMode::Infix, AlignTask::Locations);
    let res = rsedlib::edlib_align(anchor, read, &param).ok()?;
    if res.edit_distance < 0 || res.locations.is_empty() {
        return None;
    }
    if res.locations.iter().any(|&(_, e)| e == usize::MAX) {
        return None;
    }
    let locs: Vec<(usize, usize)> = res.locations.iter().map(|&(s, e)| (s, e + 1)).collect();
    let best = if locs.len() == 1 || expected.is_none() {
        locs[0]
    } else {
        let exp = expected.unwrap_or(0) as i64;
        *locs
            .iter()
            .min_by_key(|&&(s, _)| (s as i64 - exp).unsigned_abs())
            .unwrap_or(&locs[0])
    };
    Some((best.0, best.1, res.edit_distance))
}

pub(crate) fn k_for_anchor(anchor: &str, mode: AnchorMode) -> i32 {
    if mode == AnchorMode::Anchor {
        let len = anchor.chars().count();
        ((0.25 * len as f64).round_ties_even() as i32).max(1)
    } else {
        0
    }
}

pub fn measure_locus(
    seqs: &[String],
    template: Option<&str>,
    hits: &[SsrHit],
    params: &MeasureParams,
) -> LocusMeasurement {
    let specs = match template {
        Some(t) if !t.is_empty() => build_region_specs(t, hits, params),
        _ => Vec::new(),
    };
    measure_locus_with_specs(seqs, template, specs, params)
}

/// Like [`measure_locus`], but builds regions with the canonical
/// non-overlapping tiling resolver (used by `reference_anchored`).
pub fn measure_locus_resolved(
    seqs: &[String],
    template: Option<&str>,
    hits: &[SsrHit],
    params: &MeasureParams,
) -> LocusMeasurement {
    let specs = match template {
        Some(t) if !t.is_empty() => build_region_specs_resolved(t, hits, params),
        _ => Vec::new(),
    };
    measure_locus_with_specs(seqs, template, specs, params)
}

fn measure_locus_with_specs(
    seqs: &[String],
    template: Option<&str>,
    mut specs: Vec<RegionSpec>,
    params: &MeasureParams,
) -> LocusMeasurement {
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
    if seqs.is_empty() || template.is_empty() || specs.is_empty() {
        return out;
    }
    let mut refined_flags = vec![false; specs.len()];
    if params.repeat_normalize {
        let (refined_specs, flags) = refine_mode_specs(template, specs, seqs, params);
        specs = refined_specs;
        refined_flags = flags;
    }
    let t_len = template.len();
    let region_confident: Vec<bool> = if params.repeat_normalize {
        specs
            .iter()
            .enumerate()
            .map(|(i, sp)| {
                !refined_flags.get(i).copied().unwrap_or(false)
                    && sp.unit > 0
                    && sp.span.is_multiple_of(sp.unit)
                    && normalize::template_region_purity(
                        template.as_bytes(),
                        sp.start,
                        sp.end,
                        &sp.motifs,
                        sp.unit,
                    ) >= params.normalize_cfg.min_template_purity
            })
            .collect()
    } else {
        vec![false; specs.len()]
    };
    let mut regions: Vec<RegionMeasurement> = specs
        .into_iter()
        .map(|spec| {
            let k_left = k_for_anchor(&spec.left_anchor, spec.left_mode);
            let k_right = k_for_anchor(&spec.right_anchor, spec.right_mode);
            RegionMeasurement {
                spec,
                k_left,
                k_right,
                counts_adj: BTreeMap::new(),
                counts_ext: BTreeMap::new(),
                counts_raw: BTreeMap::new(),
                counts: BTreeMap::new(),
                n_missing: 0,
            }
        })
        .collect();
    let multi = regions.len() > 1;
    let mut vec_counts: BTreeMap<Vec<i32>, u64> = BTreeMap::new();
    for sq in seqs {
        let read = sq.as_bytes();
        let read_len = read.len() as i64;
        let mut vals: Vec<i32> = Vec::with_capacity(regions.len());
        let mut ok_all = true;
        for (ridx, rg) in regions.iter_mut().enumerate() {
            let l_res: Option<i64> = if rg.spec.left_mode == AnchorMode::Anchor {
                match find_best(
                    rg.spec.left_anchor.as_bytes(),
                    read,
                    rg.k_left,
                    Some(rg.spec.l_start_t),
                ) {
                    Some(lm) => Some(lm.1 as i64 + rg.spec.pad_l as i64),
                    None => None,
                }
            } else {
                let l = rg.spec.start as i64;
                if read_len < l {
                    None
                } else {
                    Some(l)
                }
            };
            let Some(l) = l_res else {
                rg.n_missing += 1;
                vals.push(0);
                ok_all = false;
                continue;
            };
            let r_res: Option<i64> = if rg.spec.right_mode == AnchorMode::Anchor {
                let expected_r = read_len - (t_len as i64 - rg.spec.r_start_t as i64);
                let expected = if expected_r < 0 {
                    0
                } else {
                    expected_r as usize
                };
                match find_best(
                    rg.spec.right_anchor.as_bytes(),
                    read,
                    rg.k_right,
                    Some(expected),
                ) {
                    Some(rm) => Some(rm.0 as i64 - rg.spec.pad_r as i64),
                    None => None,
                }
            } else {
                Some(read_len - (t_len as i64 - rg.spec.end as i64))
            };
            let Some(r) = r_res else {
                rg.n_missing += 1;
                vals.push(0);
                ok_all = false;
                continue;
            };
            let a = r - l + rg.spec.pad_l as i64 + rg.spec.pad_r as i64;
            let d = r - l;
            if d < -60 || d > 3 * t_len as i64 + 300 {
                rg.n_missing += 1;
                vals.push(0);
                ok_all = false;
                continue;
            }
            let d_i = d as i32;
            let a_i = a.max(0) as i32;
            let adj_i = d.max(0) as i32;
            let norm_i = if params.repeat_normalize && region_confident[ridx] {
                normalize::normalize_read_len(
                    read,
                    l,
                    r,
                    &rg.spec.motifs,
                    rg.spec.unit,
                    &params.normalize_cfg,
                )
                .unwrap_or(adj_i)
            } else {
                adj_i
            };
            *rg.counts_raw.entry(d_i).or_insert(0) += 1;
            *rg.counts_ext.entry(a_i).or_insert(0) += 1;
            *rg.counts_adj.entry(norm_i).or_insert(0) += 1;
            *rg.counts.entry(norm_i).or_insert(0) += 1;
            vals.push(norm_i);
        }
        if multi && ok_all {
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
    use crate::model::{AnchorMode, RegionMeasurement};
    use serde_json::Value;
    use std::collections::BTreeMap;

    fn load_fixture(name: &str) -> Value {
        let text = match name {
            "build_region_specs_cases.json" => {
                include_str!("../tests/fixtures/build_region_specs_cases.json")
            }
            "measure_cases.json" => include_str!("../tests/fixtures/measure_cases.json"),
            other => panic!("unknown fixture: {other}"),
        };
        serde_json::from_str(text).expect("fixture must be valid json")
    }

    fn j_u64(v: &Value) -> u64 {
        v.as_u64().expect("expected unsigned integer")
    }

    fn j_i64(v: &Value) -> i64 {
        v.as_i64().expect("expected integer")
    }

    fn j_str(v: &Value) -> &str {
        v.as_str().expect("expected string")
    }

    fn parse_params(v: &Value) -> MeasureParams {
        MeasureParams {
            merge_gap: j_u64(&v["merge_gap"]) as usize,
            anchor_len: j_u64(&v["anchor_len"]) as usize,
            min_anchor: j_u64(&v["min_anchor"]) as usize,
            min_ssr_len: j_u64(&v["min_ssr_len"]) as usize,
            pad: j_u64(&v["pad"]) as usize,
            repeat_normalize: false,
            split_ssr_regions: false,
            disjoint_ssr_regions: false,
            normalize_cfg: NormalizeConfig::default(),
        }
    }

    fn parse_hits(v: &Value) -> Vec<SsrHit> {
        v.as_array()
            .expect("hits array")
            .iter()
            .map(|h| SsrHit {
                start: j_u64(&h["start"]) as usize,
                end: j_u64(&h["end"]) as usize,
                motif: j_str(&h["motif"]).to_string(),
                unit: j_u64(&h["unit"]) as usize,
                reps: j_u64(&h["reps"]) as usize,
            })
            .collect()
    }

    fn parse_mode(v: &Value) -> AnchorMode {
        match j_str(v) {
            "anchor" => AnchorMode::Anchor,
            "prefix" => AnchorMode::Prefix,
            "suffix" => AnchorMode::Suffix,
            other => panic!("unknown anchor mode: {other}"),
        }
    }

    fn parse_spec(v: &Value) -> RegionSpec {
        RegionSpec {
            idx: j_u64(&v["idx"]) as usize,
            start: j_u64(&v["start"]) as usize,
            end: j_u64(&v["end"]) as usize,
            span: j_u64(&v["span"]) as usize,
            motifs: j_str(&v["motifs"]).to_string(),
            unit: j_u64(&v["unit"]) as usize,
            left_anchor: j_str(&v["left_anchor"]).to_string(),
            right_anchor: j_str(&v["right_anchor"]).to_string(),
            left_mode: parse_mode(&v["left_mode"]),
            right_mode: parse_mode(&v["right_mode"]),
            pad_l: j_u64(&v["pad_l"]) as usize,
            pad_r: j_u64(&v["pad_r"]) as usize,
            l_start_t: j_u64(&v["l_start_t"]) as usize,
            r_start_t: j_u64(&v["r_start_t"]) as usize,
        }
    }

    fn parse_pairs_i32(v: &Value) -> BTreeMap<i32, u64> {
        v.as_array()
            .expect("pair array")
            .iter()
            .map(|p| {
                let pair = p.as_array().expect("pair");
                assert_eq!(pair.len(), 2);
                (j_i64(&pair[0]) as i32, j_u64(&pair[1]))
            })
            .collect()
    }

    fn parse_pairs_usize(v: &Value) -> BTreeMap<usize, u64> {
        v.as_array()
            .expect("pair array")
            .iter()
            .map(|p| {
                let pair = p.as_array().expect("pair");
                assert_eq!(pair.len(), 2);
                (j_u64(&pair[0]) as usize, j_u64(&pair[1]))
            })
            .collect()
    }

    fn parse_vec_counts(v: &Value) -> BTreeMap<Vec<i32>, u64> {
        v.as_array()
            .expect("vec_counts array")
            .iter()
            .map(|e| {
                let vec = e["vec"]
                    .as_array()
                    .expect("vec array")
                    .iter()
                    .map(|x| j_i64(x) as i32)
                    .collect();
                (vec, j_u64(&e["count"]))
            })
            .collect()
    }

    fn parse_region_measurement(v: &Value) -> RegionMeasurement {
        RegionMeasurement {
            spec: parse_spec(&v["spec"]),
            k_left: j_i64(&v["k_left"]) as i32,
            k_right: j_i64(&v["k_right"]) as i32,
            counts_adj: parse_pairs_i32(&v["counts_adj"]),
            counts_ext: parse_pairs_i32(&v["counts_ext"]),
            counts_raw: parse_pairs_i32(&v["counts_raw"]),
            counts: parse_pairs_i32(&v["counts"]),
            n_missing: j_u64(&v["n_missing"]),
        }
    }

    fn assert_spec_eq(ctx: &str, got: &RegionSpec, exp: &RegionSpec) {
        assert_eq!(got.idx, exp.idx, "{ctx}: idx");
        assert_eq!(got.start, exp.start, "{ctx}: start");
        assert_eq!(got.end, exp.end, "{ctx}: end");
        assert_eq!(got.span, exp.span, "{ctx}: span");
        assert_eq!(got.motifs, exp.motifs, "{ctx}: motifs");
        assert_eq!(got.unit, exp.unit, "{ctx}: unit");
        assert_eq!(got.left_anchor, exp.left_anchor, "{ctx}: left_anchor");
        assert_eq!(got.right_anchor, exp.right_anchor, "{ctx}: right_anchor");
        assert_eq!(got.left_mode, exp.left_mode, "{ctx}: left_mode");
        assert_eq!(got.right_mode, exp.right_mode, "{ctx}: right_mode");
        assert_eq!(got.pad_l, exp.pad_l, "{ctx}: pad_l");
        assert_eq!(got.pad_r, exp.pad_r, "{ctx}: pad_r");
        assert_eq!(got.l_start_t, exp.l_start_t, "{ctx}: l_start_t");
        assert_eq!(got.r_start_t, exp.r_start_t, "{ctx}: r_start_t");
    }

    #[test]
    fn build_region_specs_matches_fixtures() {
        let cases = load_fixture("build_region_specs_cases.json");
        let cases = cases.as_array().expect("cases array");
        assert_eq!(cases.len(), 12);
        for case in cases {
            let name = j_str(&case["name"]);
            let template = j_str(&case["template"]);
            let hits = parse_hits(&case["hits"]);
            let params = parse_params(&case["params"]);
            let expected: Vec<RegionSpec> = case["expected"]
                .as_array()
                .expect("expected array")
                .iter()
                .map(parse_spec)
                .collect();
            let got = build_region_specs(template, &hits, &params);
            assert_eq!(
                got.len(),
                expected.len(),
                "case {name}: region count mismatch"
            );
            for (i, (g, e)) in got.iter().zip(expected.iter()).enumerate() {
                assert_spec_eq(&format!("case {name}[{i}]"), g, e);
            }
        }
    }

    #[test]
    fn measure_locus_matches_fixtures() {
        let cases = load_fixture("measure_cases.json");
        let cases = cases.as_array().expect("cases array");
        assert_eq!(cases.len(), 13);
        for case in cases {
            let name = j_str(&case["name"]);
            let template = case["template"].as_str();
            let seqs: Vec<String> = case["seqs"]
                .as_array()
                .expect("seqs array")
                .iter()
                .map(|s| j_str(s).to_string())
                .collect();
            let hits = parse_hits(&case["hits"]);
            let params = parse_params(&case["params"]);
            let exp = &case["expected"];

            let got = measure_locus(&seqs, template, &hits, &params);
            let got = &got;

            assert_eq!(got.barcode, "", "case {name}: barcode");
            assert_eq!(got.primer, "", "case {name}: primer");
            assert_eq!(got.n_reads, j_u64(&exp["n_reads"]), "case {name}: n_reads");
            assert_eq!(
                got.template_len,
                j_u64(&exp["template_len"]) as usize,
                "case {name}: template_len"
            );
            assert_eq!(
                got.raw_len_counts,
                parse_pairs_usize(&exp["raw_len_counts"]),
                "case {name}: raw_len_counts"
            );

            let exp_regions: Vec<RegionMeasurement> = exp["regions"]
                .as_array()
                .expect("regions array")
                .iter()
                .map(parse_region_measurement)
                .collect();
            assert_eq!(
                got.regions.len(),
                exp_regions.len(),
                "case {name}: region count"
            );
            for (i, (g, e)) in got.regions.iter().zip(exp_regions.iter()).enumerate() {
                let ctx = format!("case {name}[{i}]");
                assert_spec_eq(&ctx, &g.spec, &e.spec);
                assert_eq!(g.k_left, e.k_left, "{ctx}: k_left");
                assert_eq!(g.k_right, e.k_right, "{ctx}: k_right");
                assert_eq!(g.counts_adj, e.counts_adj, "{ctx}: counts_adj");
                assert_eq!(g.counts_ext, e.counts_ext, "{ctx}: counts_ext");
                assert_eq!(g.counts_raw, e.counts_raw, "{ctx}: counts_raw");
                assert_eq!(g.counts, e.counts, "{ctx}: counts");
                assert_eq!(g.n_missing, e.n_missing, "{ctx}: n_missing");
            }
            assert_eq!(
                got.vec_counts,
                parse_vec_counts(&exp["vec_counts"]),
                "case {name}: vec_counts"
            );
        }
    }

    #[test]
    fn find_best_selects_location_nearest_expected() {
        // Two exact copies of the anchor at offsets 0 and 10 ... A 10 bp anchor
        // repeated with a spacer, plus a third copy near the end.
        let anchor = b"ACGTACGTAC";
        let mut read = Vec::new();
        read.extend_from_slice(anchor); // 0..10
        read.extend_from_slice(b"TTTTT"); // 10..15
        read.extend_from_slice(anchor); // 15..25
        read.extend_from_slice(b"GGGGGGGGGG"); // 25..35
        read.extend_from_slice(anchor); // 35..45

        assert_eq!(find_best(anchor, &read, 0, None), Some((0, 10, 0)));
        assert_eq!(find_best(anchor, &read, 0, Some(0)), Some((0, 10, 0)));
        assert_eq!(find_best(anchor, &read, 0, Some(20)), Some((15, 25, 0)));
        assert_eq!(find_best(anchor, &read, 0, Some(36)), Some((35, 45, 0)));
        assert_eq!(find_best(anchor, &read, 0, Some(8)), Some((15, 25, 0)));
        // Equidistant ties keep the first location (starts 15 and 35 at expected 25).
        assert_eq!(find_best(anchor, &read, 0, Some(25)), Some((15, 25, 0)));
    }

    #[test]
    fn find_best_rejects_beyond_k_and_accepts_within_k() {
        let anchor = b"ACGTACGT";
        let read = b"ACGTTCGT";
        // One mismatch fits k=1.
        assert_eq!(find_best(anchor, read, 1, None), Some((0, 8, 1)));
        assert_eq!(find_best(anchor, read, 0, None), None);
        // Completely unrelated sequence is rejected for small k.
        assert_eq!(find_best(b"AAAAAAAA", b"TTTTTTTT", 2, None), None);
        // Unrestricted k (negative) finds the best alignment.
        assert_eq!(find_best(anchor, read, -1, None), Some((0, 8, 1)));
    }

    #[test]
    fn find_best_handles_empty_inputs() {
        assert_eq!(find_best(b"", b"ACGT", 1, None), None);
        assert_eq!(find_best(b"ACGT", b"", 1, None), None);
        assert_eq!(find_best(b"", b"", 1, None), None);
        // Empty read with large k still must not produce usize::MAX end.
        assert_eq!(find_best(b"AC", b"", 5, None), None);
    }

    #[test]
    fn repeat_normalization_default_path_preserves_raw_counts() {
        let cases = load_fixture("measure_cases.json");
        let case = cases
            .as_array()
            .expect("cases array")
            .iter()
            .find(|c| j_str(&c["name"]) == "real_S18__PM40F")
            .expect("real_S18__PM40F fixture");
        let template = case["template"].as_str();
        let seqs: Vec<String> = case["seqs"]
            .as_array()
            .unwrap()
            .iter()
            .map(|s| j_str(s).to_string())
            .collect();
        let hits = parse_hits(&case["hits"]);
        let mut params = parse_params(&case["params"]);
        assert!(!params.repeat_normalize);
        let off = measure_locus(&seqs, template, &hits, &params);

        params.repeat_normalize = true;
        let on = measure_locus(&seqs, template, &hits, &params);
        assert_eq!(on.n_reads, off.n_reads);
        assert_eq!(on.template_len, off.template_len);
        assert_eq!(on.raw_len_counts, off.raw_len_counts);
        assert_eq!(on.regions.len(), off.regions.len());
        let mut any_changed = false;
        for (go, gr) in on.regions.iter().zip(off.regions.iter()) {
            assert_eq!(go.counts, go.counts_adj);
            assert_eq!(go.n_missing, gr.n_missing);
            assert_eq!(
                go.counts_adj.values().sum::<u64>(),
                go.counts_raw.values().sum::<u64>()
            );
            if go.spec != gr.spec || go.counts_adj != gr.counts_adj {
                any_changed = true;
            }
        }
        assert!(
            any_changed,
            "read-feedback flank refinement should alter real_S18__PM40F measurement"
        );
        let on_vec_sum: u64 = on.vec_counts.values().sum();
        let off_vec_sum: u64 = off.vec_counts.values().sum();
        assert_eq!(on_vec_sum, off_vec_sum);
    }

    #[test]
    fn resolved_tiling_selects_ag_plus_tag_not_overlapping_agt() {
        let hits = vec![
            SsrHit {
                start: 148,
                end: 152,
                motif: "AG".into(),
                unit: 2,
                reps: 2,
            },
            SsrHit {
                start: 150,
                end: 156,
                motif: "AGT".into(),
                unit: 3,
                reps: 2,
            },
            SsrHit {
                start: 151,
                end: 157,
                motif: "GTA".into(),
                unit: 3,
                reps: 2,
            },
            SsrHit {
                start: 152,
                end: 158,
                motif: "TAG".into(),
                unit: 3,
                reps: 2,
            },
        ];
        let sel = resolve_nonoverlapping_hits(&hits);
        let toks: Vec<(usize, usize, &str)> = sel
            .iter()
            .map(|h| (h.start, h.end, h.motif.as_str()))
            .collect();
        assert_eq!(toks, vec![(148, 152, "AG"), (152, 158, "TAG")]);
    }

    #[test]
    fn resolved_builder_merges_ag_and_tag_compound_region() {
        let left = "GCTAGCTTACGGATTACAGCTTAGCGGCCA";
        let right = "GTCAGTTGCAATGCCAGGATCAGCTTGACC";
        let template = format!("{left}AGAGTAGTAG{right}");
        let off = left.len();
        let hits = vec![
            SsrHit {
                start: off,
                end: off + 4,
                motif: "AG".into(),
                unit: 2,
                reps: 2,
            },
            SsrHit {
                start: off + 2,
                end: off + 8,
                motif: "AGT".into(),
                unit: 3,
                reps: 2,
            },
            SsrHit {
                start: off + 3,
                end: off + 9,
                motif: "GTA".into(),
                unit: 3,
                reps: 2,
            },
            SsrHit {
                start: off + 4,
                end: off + 10,
                motif: "TAG".into(),
                unit: 3,
                reps: 2,
            },
        ];
        let params = MeasureParams::default();
        let specs = build_region_specs_resolved(&template, &hits, &params);
        assert_eq!(specs.len(), 1);
        let sp = &specs[0];
        assert_eq!((sp.start, sp.end, sp.span), (off, off + 10, 10));
        assert_eq!(sp.unit, 2);
        assert_eq!(sp.motifs, "AGx2;TAGx2");
    }
}
