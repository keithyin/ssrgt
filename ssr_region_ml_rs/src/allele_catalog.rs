//! PRD-03 AlleleCatalog v1 (`prod_catalog_v1`).
//!
//! Per `(run, barcode, primer)` amplicon, isolated:
//! 1. primer-end trimming (F / rc(R)) with automatic insert-only fallback;
//! 2. whole-amplicon allele catalog built from exact-sequence counts with
//!    CIGAR event-signature denoising (majority consensus + multiplicity);
//! 3. de-novo SSR discovery on every catalog member and backbone coordinate
//!    mapping via global NW CIGAR + merged loci;
//! 4. cross-allele LCP/LCS, boundary allele-specific groups and minimal unique
//!    boundary k-mers (`unique_kmer`);
//! 5. four measurement modes (Tract default, Cigar/CigarDiff, CigarNorm,
//!    AlleleTemplateTract) with anomaly protection;
//! 6. compatible `LocusMeasurement` + 37-column `FlankRow` output and catalog
//!    sidecar diagnostics.
//!
//! Nothing is shared across amplicons or runs; all caches are function-local.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};
use rsedlib::edlib_align;
use rsedlib::param::{AlignMode, AlignTask, CigarFmt, EdlibAlignParam};

use crate::cli::{CatalogMeasureMode, PrimerMode};
use crate::flank::{self, FlankRow};
use crate::model::{AnchorMode, LocusMeasurement, RegionMeasurement, RegionSpec};
use crate::normalize::{self, NormalizeConfig};
use crate::ssr;
use crate::unique_kmer::{self, KmerSide};

/// Primer pair used for primer-end trimming (`rc_rev` is the reverse
/// complement of the reverse primer, i.e. the 3' read end sequence).
#[derive(Clone, Debug)]
pub struct PrimerPair {
    pub fwd: String,
    pub rc_rev: String,
}

pub fn reverse_complement(seq: &str) -> String {
    seq.bytes()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            b'N' => 'N',
            other => other as char,
        })
        .collect()
}

/// Load primer pairs from a primer table via the same parser used by amplicut.
pub fn load_primer_pairs(path: &Path) -> Result<HashMap<String, PrimerPair>> {
    let loaded = amplicut::load_primers(path)
        .with_context(|| format!("cannot load primer table {}", path.display()))?;
    let mut out = HashMap::new();
    for p in loaded {
        let fwd = p.forward.trim().to_ascii_uppercase();
        let rev = p.reverse.trim().to_ascii_uppercase();
        let rc_rev = reverse_complement(&rev);
        out.insert(p.name, PrimerPair { fwd, rc_rev });
    }
    Ok(out)
}

/// PRD-03 catalog configuration (defaults match the PRD table / prototype).
#[derive(Clone, Debug)]
pub struct CatalogConfig {
    pub primer_trim_max_edits: i32,
    pub primer_trim_slack: usize,
    pub primer_mode: PrimerMode,
    pub min_catalog_reads: usize,
    pub min_catalog_frac: f64,
    pub max_catalog_size: usize,
    pub backbone_min_support: f64,
    pub backbone_min_support_frac: f64,
    pub max_templates: usize,
    pub allele_tmpl_support_frac: f64,
    pub measure_mode: CatalogMeasureMode,
    pub min_ssr_len: usize,
    pub hit_merge_gap: usize,
    pub locus_merge_gap: usize,
    pub min_repeat_copies: u8,
    pub unique_k_min: usize,
    pub unique_k_max: usize,
    pub min_read_unique_frac: f64,
    pub lcs_lcp_flank_bp: usize,
    pub min_public_flank: usize,
    pub boundary_specific_window: usize,
    pub max_region_len: usize,
    pub anomaly_span_mult: f64,
    pub anomaly_low_support_frac: f64,
    /// Minimum support (reads / fraction of used reads) for a catalog allele
    /// to contribute to cross-allele LCP/LCS/boundary features used by the
    /// run-local hybrid gate.  Low-support error variants otherwise flip the
    /// gate between runs of different depth.
    pub flank_feature_min_support: f64,
    pub flank_feature_min_frac: f64,
    /// Catalog members outside this length band relative to the modal
    /// amplicon length are rejected as rearrangements/dimers (e.g. PM29F).
    pub member_len_band_low: f64,
    pub member_len_band_high: f64,
    pub min_flank_len: usize,
}

impl Default for CatalogConfig {
    fn default() -> Self {
        Self {
            primer_trim_max_edits: 3,
            primer_trim_slack: 6,
            primer_mode: PrimerMode::Auto,
            min_catalog_reads: 3,
            min_catalog_frac: 0.005,
            max_catalog_size: 32,
            backbone_min_support: 5.0,
            backbone_min_support_frac: 0.30,
            max_templates: 5,
            allele_tmpl_support_frac: 0.15,
            measure_mode: CatalogMeasureMode::Tract,
            min_ssr_len: flank::MIN_SSR_LEN,
            hit_merge_gap: flank::HIT_MERGE_GAP,
            locus_merge_gap: 12,
            min_repeat_copies: 3,
            unique_k_min: 6,
            unique_k_max: 25,
            min_read_unique_frac: 0.90,
            lcs_lcp_flank_bp: 30,
            min_public_flank: 15,
            boundary_specific_window: 10,
            max_region_len: 1500,
            anomaly_span_mult: 3.0,
            anomaly_low_support_frac: 0.15,
            flank_feature_min_support: 10.0,
            flank_feature_min_frac: 0.10,
            member_len_band_low: 0.25,
            member_len_band_high: 2.5,
            min_flank_len: 8,
        }
    }
}

// ---------------------------------------------------------------------------
// Primer-end trimming
// ---------------------------------------------------------------------------

fn align_end_locations(pattern: &str, text: &str, max_edits: i32) -> Option<Vec<(usize, usize)>> {
    if pattern.is_empty() || text.is_empty() {
        return None;
    }
    let param = EdlibAlignParam::new(max_edits, AlignMode::Infix, AlignTask::Locations);
    let res = edlib_align(pattern.as_bytes(), text.as_bytes(), &param).ok()?;
    if res.edit_distance < 0 {
        return None;
    }
    let locs: Vec<(usize, usize)> = res
        .locations
        .iter()
        .filter(|&&(_, e)| e != usize::MAX)
        .map(|&(s, e)| (s, e + 1))
        .collect();
    if locs.is_empty() {
        None
    } else {
        Some(locs)
    }
}

/// Trim the forward primer at the 5' end and `rc(rev)` at the 3' end allowing
/// at most `max_edits` edits within `slack` flanking bases.  Returns `None` if
/// either primer end cannot be matched or the remaining insert is shorter
/// than 15 bp.
pub fn trim_read(
    seq: &str,
    fwd: &str,
    rc_rev: &str,
    max_edits: i32,
    slack: usize,
) -> Option<String> {
    if fwd.is_empty() || rc_rev.is_empty() || seq.len() < 15 {
        return None;
    }
    let st = if seq.starts_with(fwd) {
        fwd.len()
    } else {
        let l = (fwd.len() + slack).min(seq.len());
        let sub = &seq[..l];
        let locs = align_end_locations(fwd, sub, max_edits)?;
        let min_cov = fwd
            .len()
            .min(sub.len())
            .saturating_sub(max_edits.max(0) as usize);
        let tol_start = slack.saturating_sub(2);
        let cand: Vec<(usize, usize)> = locs
            .into_iter()
            .filter(|&(s, e)| s <= tol_start && e >= min_cov)
            .collect();
        if cand.is_empty() {
            return None;
        }
        cand.iter().map(|&(_, e)| e).max().unwrap_or(0)
    };

    let en = if seq.ends_with(rc_rev) {
        seq.len() - rc_rev.len()
    } else {
        let l = rc_rev.len() + slack;
        let start = seq.len().saturating_sub(l);
        let sub = &seq[start..];
        let locs = align_end_locations(rc_rev, sub, max_edits)?;
        let tol_end = slack.saturating_sub(2);
        let cand: Vec<(usize, usize)> = locs
            .into_iter()
            .filter(|&(_, e)| e + tol_end >= sub.len())
            .collect();
        if cand.is_empty() {
            return None;
        }
        // Python `max(locs)` compares (start, end) lexicographically.
        let (s, _e) = cand.iter().copied().max().unwrap_or((0, 0));
        start + s
    };
    if en > seq.len() || en < st || en - st < 15 {
        return None;
    }
    Some(seq[st..en].to_string())
}

// ---------------------------------------------------------------------------
// CIGAR helpers
// ---------------------------------------------------------------------------

fn parse_cigar_ops(cigar: &str) -> Vec<(usize, char)> {
    let mut out = Vec::new();
    let bytes = cigar.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        let start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        if i == start || i >= bytes.len() {
            break;
        }
        let n: usize = cigar[start..i].parse().unwrap_or(0);
        let op = bytes[i] as char;
        i += 1;
        if n > 0 {
            out.push((n, op));
        }
    }
    out
}

/// Query-boundary -> target-boundary map matching the prototype's
/// `q_to_t_map`: unconsumed query boundaries fall back to the final target
/// coordinate.
fn q_to_t_map(cigar: &str, qlen: usize, tlen: usize) -> Vec<usize> {
    let mut q2t: Vec<Option<usize>> = vec![None; qlen + 1];
    let mut q = 0usize;
    let mut t = 0usize;
    q2t[0] = Some(0);
    for (n, op) in parse_cigar_ops(cigar) {
        match op {
            '=' | 'X' | 'M' => {
                for _ in 0..n {
                    if q < qlen {
                        q += 1;
                    }
                    if t < tlen {
                        t += 1;
                    }
                    if q <= qlen {
                        q2t[q] = Some(t);
                    }
                }
            }
            'I' => {
                for _ in 0..n {
                    if q < qlen {
                        q += 1;
                    }
                    if q <= qlen {
                        q2t[q] = Some(t);
                    }
                }
            }
            'D' => {
                for _ in 0..n {
                    if t < tlen {
                        t += 1;
                    }
                }
            }
            _ => {}
        }
    }
    let final_t = t;
    q2t.into_iter()
        .map(|v| v.unwrap_or(final_t))
        .collect()
}

/// Target-boundary -> query-boundary map for an HW (Infix) alignment located
/// at target offset `t_start` (prototype `t_to_q_map`).
fn t_to_q_map(cigar: &str, t_start: usize) -> HashMap<usize, usize> {
    let mut m: HashMap<usize, usize> = HashMap::new();
    let mut q = 0usize;
    let mut t = t_start;
    m.insert(t, q);
    for (n, op) in parse_cigar_ops(cigar) {
        match op {
            '=' | 'X' | 'M' => {
                for _ in 0..n {
                    t += 1;
                    q += 1;
                    m.insert(t, q);
                }
            }
            'D' => {
                for _ in 0..n {
                    t += 1;
                    m.insert(t, q);
                }
            }
            'I' => {
                q += n;
                m.insert(t, q);
            }
            _ => {}
        }
    }
    m
}

/// Event signature: non-match edit events with their query/target offsets and
/// lengths.  Exact sequences sharing a signature are treated as sequencing
/// error variants of the same allele during catalog denoising.
fn event_signature(cigar: &str) -> String {
    let mut q = 0usize;
    let mut t = 0usize;
    let mut sig = String::new();
    for (n, op) in parse_cigar_ops(cigar) {
        match op {
            '=' | 'M' => {
                q += n;
                t += n;
            }
            'X' => {
                sig.push_str(&format!("X{n}@{q},{t};"));
                q += n;
                t += n;
            }
            'I' => {
                sig.push_str(&format!("I{n}@{q},{t};"));
                q += n;
            }
            'D' => {
                sig.push_str(&format!("D{n}@{q},{t};"));
                t += n;
            }
            _ => {}
        }
    }
    sig
}

fn align_global_cigar(query: &str, target: &str) -> Option<(String, usize)> {
    let mut param = EdlibAlignParam::new(-1, AlignMode::Global, AlignTask::Path);
    param.set_cigar_fmt(CigarFmt::Extended);
    let res = edlib_align(query.as_bytes(), target.as_bytes(), &param).ok()?;
    if res.edit_distance < 0 {
        return None;
    }
    Some((res.cigar.unwrap_or_default(), res.edit_distance as usize))
}

fn align_hw_path(query: &str, target: &str) -> Option<(i64, usize, String)> {
    let mut param = EdlibAlignParam::new(-1, AlignMode::Infix, AlignTask::Path);
    param.set_cigar_fmt(CigarFmt::Extended);
    let res = edlib_align(query.as_bytes(), target.as_bytes(), &param).ok()?;
    if res.edit_distance < 0 {
        return None;
    }
    let loc_start = res.locations.first().map(|&(s, _)| s).unwrap_or(0);
    Some((res.edit_distance as i64, loc_start, res.cigar.unwrap_or_default()))
}

// ---------------------------------------------------------------------------
// Catalog data structures
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct CatalogMember {
    seq: String,
    support: usize,
    is_backbone: bool,
    edit_distance: usize,
    q2t: Vec<usize>,
}

struct CatalogBuild {
    backbone: String,
    mode_len: usize,
    members: Vec<CatalogMember>,
}

#[derive(Clone, Debug)]
struct Instance {
    allele: usize,
    start: usize,
    end: usize,
    span: usize,
    unit: usize,
    motifs: String,
    motif_norms: String,
    support: usize,
    is_backbone: bool,
    ms: usize,
    me: usize,
}

#[derive(Clone, Debug)]
struct RawLocus {
    seed_ms: usize,
    seed_me: usize,
    lo: usize,
    hi: usize,
    instances: Vec<Instance>,
}

#[derive(Clone, Debug)]
struct LocusData {
    seed_ms: usize,
    seed_me: usize,
    lo: usize,
    hi: usize,
    instances: Vec<Instance>,
    rep: Instance,
    tmpl_ai: usize,
    unit: usize,
    span: usize,
    motifs: String,
    motif_norms: String,
    tmpl_start: usize,
    tmpl_end: usize,
    allele_regs: BTreeMap<usize, AlleleReg>,
    by_allele: BTreeMap<usize, Instance>,
    lcs_len: usize,
    lcp_len: usize,
    low_public_flank: bool,
    compound_instability: bool,
    n_boundary_groups: usize,
    n_alleles_with_region: usize,
    boundary_allele_specific: bool,
    left_flank_bb: String,
    right_flank_bb: String,
    left_flank_cat: String,
    right_flank_cat: String,
    unique_k_left: Option<usize>,
    unique_km_left: String,
    unique_k_right: Option<usize>,
    unique_km_right: String,
    left_kmer_hit_frac: f64,
    left_kmer_unique_frac: f64,
    right_kmer_hit_frac: f64,
    right_kmer_unique_frac: f64,
    counts: BTreeMap<i32, u64>,
    n_missing: u64,
    n_obs: u64,
}

#[derive(Clone, Debug)]
pub struct AlleleReg {
    pub start: usize,
    pub end: usize,
    pub span: usize,
    pub unit: usize,
    pub motifs: String,
}

// ---------------------------------------------------------------------------
// Catalog construction
// ---------------------------------------------------------------------------

fn choose_backbone(exact: &[(String, usize)], cfg: &CatalogConfig) -> Option<(String, usize)> {
    if exact.is_empty() {
        return None;
    }
    let mut len_counts: BTreeMap<usize, u64> = BTreeMap::new();
    for (s, c) in exact {
        *len_counts.entry(s.len()).or_insert(0) += *c as u64;
    }
    // Highest total count, tie smallest length.
    let mode_len = len_counts
        .iter()
        .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
        .map(|(&l, _)| l)
        .unwrap_or(0);
    let lo = 0.5 * mode_len as f64;
    let hi = 1.5 * mode_len as f64;
    let mut band: Vec<&(String, usize)> = exact
        .iter()
        .filter(|(s, _)| {
            let l = s.len() as f64;
            lo <= l && l <= hi
        })
        .collect();
    if band.is_empty() {
        band = exact.iter().collect();
    }
    let maxc = band.iter().map(|(_, c)| *c).max().unwrap_or(0);
    let thr = cfg
        .backbone_min_support
        .max(cfg.backbone_min_support_frac * maxc as f64);
    let mut long_cands: Vec<&(String, usize)> = band
        .iter()
        .copied()
        .filter(|(_, c)| *c as f64 >= thr)
        .collect();
    let backbone = if !long_cands.is_empty() {
        long_cands.sort_by(|a, b| b.0.len().cmp(&a.0.len()).then_with(|| a.0.cmp(&b.0)));
        long_cands[0].0.clone()
    } else {
        // Fallback: max count, tie smaller length, then lexicographically smallest.
        let mut all: Vec<&(String, usize)> = exact.iter().collect();
        all.sort_by(|a, b| {
            b.1.cmp(&a.1)
                .then_with(|| a.0.len().cmp(&b.0.len()))
                .then_with(|| a.0.cmp(&b.0))
        });
        all[0].0.clone()
    };
    Some((backbone, mode_len))
}

fn build_catalog(inserts: &[String], cfg: &CatalogConfig) -> Option<CatalogBuild> {
    if inserts.is_empty() {
        return None;
    }
    let mut counts: HashMap<&str, usize> = HashMap::new();
    for s in inserts {
        *counts.entry(s.as_str()).or_insert(0) += 1;
    }
    let mut exact: Vec<(String, usize)> = counts
        .into_iter()
        .map(|(s, c)| (s.to_string(), c))
        .collect();
    exact.sort_by(|a, b| a.0.cmp(&b.0));
    let (backbone, mode_len) = choose_backbone(&exact, cfg)?;
    let bb_support = exact
        .iter()
        .find(|(s, _)| s == &backbone)
        .map(|(_, c)| *c)
        .unwrap_or(0);

    // CIGAR event-signature denoising: exact variants sharing a signature are
    // grouped; the majority exact sequence represents the group and supports
    // are summed (multiplicity preserved).
    struct Group {
        rep: String,
        rep_count: usize,
        support: usize,
        cigar: String,
        edit: usize,
        q2t: Vec<usize>,
    }
    let mut group_index: HashMap<String, usize> = HashMap::new();
    let mut groups: Vec<Group> = Vec::new();
    for (seq, count) in &exact {
        if seq == &backbone {
            continue;
        }
        let aligned = align_global_cigar(seq, &backbone);
        let sig = match &aligned {
            Some((cigar, _)) => {
                let s = event_signature(cigar);
                if s.is_empty() {
                    // No edit events -> identical to backbone (should not happen).
                    format!("eq@{}", seq.len())
                } else {
                    s
                }
            }
            None => format!("unmapped:{seq}"),
        };
        if let Some(&gi) = group_index.get(&sig) {
            let g = &mut groups[gi];
            g.support += *count;
            if *count > g.rep_count || (*count == g.rep_count && *seq < g.rep) {
                g.rep = seq.clone();
                g.rep_count = *count;
                if let Some((cigar, edit)) = &aligned {
                    g.cigar = cigar.clone();
                    g.edit = *edit;
                    g.q2t = q_to_t_map(cigar, seq.len(), backbone.len());
                }
            }
        } else {
            let (cigar, edit, q2t) = match &aligned {
                Some((cigar, edit)) => (
                    cigar.clone(),
                    *edit,
                    q_to_t_map(cigar, seq.len(), backbone.len()),
                ),
                None => (String::new(), usize::MAX, vec![0; seq.len() + 1]),
            };
            group_index.insert(sig, groups.len());
            groups.push(Group {
                rep: seq.clone(),
                rep_count: *count,
                support: *count,
                cigar,
                edit,
                q2t,
            });
        }
    }
    let thr = cfg
        .min_catalog_reads
        .max((cfg.min_catalog_frac * inserts.len() as f64).ceil() as usize);
    let len_low = cfg.member_len_band_low * mode_len as f64;
    let len_high = cfg.member_len_band_high * mode_len as f64;
    let mut member_groups: Vec<&Group> = groups
        .iter()
        .filter(|g| {
            let l = g.rep.len() as f64;
            g.support >= thr && l >= len_low && l <= len_high
        })
        .collect();
    member_groups.sort_by(|a, b| {
        b.support
            .cmp(&a.support)
            .then_with(|| a.rep.cmp(&b.rep))
    });
    member_groups.truncate(cfg.max_catalog_size.saturating_sub(1));

    let mut members: Vec<CatalogMember> = Vec::with_capacity(member_groups.len() + 1);
    let bb_q2t: Vec<usize> = (0..=backbone.len()).collect();
    members.push(CatalogMember {
        seq: backbone.clone(),
        support: bb_support,
        is_backbone: true,
        edit_distance: 0,
        q2t: bb_q2t,
    });
    for g in member_groups {
        members.push(CatalogMember {
            seq: g.rep.clone(),
            support: g.support,
            is_backbone: false,
            edit_distance: g.edit,
            q2t: g.q2t.clone(),
        });
    }
    Some(CatalogBuild {
        backbone,
        mode_len,
        members,
    })
}

// ---------------------------------------------------------------------------
// Locus discovery and merging
// ---------------------------------------------------------------------------

fn merge_loci(instances: Vec<Instance>, cfg: &CatalogConfig) -> Vec<RawLocus> {
    if instances.is_empty() {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..instances.len()).collect();
    order.sort_by(|&a, &b| {
        let ia = &instances[a];
        let ib = &instances[b];
        (if ia.is_backbone { 0u8 } else { 1u8 })
            .cmp(&(if ib.is_backbone { 0u8 } else { 1u8 }))
            .then_with(|| ib.support.cmp(&ia.support))
            .then_with(|| ia.ms.cmp(&ib.ms))
            .then_with(|| ia.me.cmp(&ib.me))
            .then_with(|| a.cmp(&b))
    });
    let mut loci: Vec<RawLocus> = Vec::new();
    for idx in order {
        let inst = instances[idx].clone();
        let mut best: Option<(usize, i64)> = None;
        for (li, loc) in loci.iter().enumerate() {
            let gap_a = inst.ms as i64 - loc.seed_me as i64;
            let gap_b = loc.seed_ms as i64 - inst.me as i64;
            let gap = gap_a.max(gap_b);
            if gap <= cfg.locus_merge_gap as i64 && best.is_none_or(|(_, bg)| gap < bg) {
                best = Some((li, gap));
            }
        }
        if let Some((li, _)) = best {
            let loc = &mut loci[li];
            loc.lo = loc.lo.min(inst.ms);
            loc.hi = loc.hi.max(inst.me);
            loc.instances.push(inst);
        } else {
            let (ms, me) = (inst.ms, inst.me);
            loci.push(RawLocus {
                seed_ms: ms,
                seed_me: me,
                lo: ms,
                hi: me,
                instances: vec![inst],
            });
        }
    }
    // Anomaly protection: drop low-support alleles whose span exceeds
    // `anomaly_span_mult` x the support-weighted modal span (or max_region_len).
    for loc in &mut loci {
        if loc.instances.is_empty() {
            continue;
        }
        let mut span_weight: BTreeMap<usize, u64> = BTreeMap::new();
        for x in &loc.instances {
            *span_weight.entry(x.span).or_insert(0) += x.support.max(1) as u64;
        }
        let mode_span = span_weight
            .iter()
            .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
            .map(|(&sp, _)| sp)
            .unwrap_or(0);
        let max_support = loc.instances.iter().map(|x| x.support).max().unwrap_or(0);
        let low_thr = (cfg.anomaly_low_support_frac * max_support as f64).ceil() as usize;
        let low_thr = low_thr.max(5);
        let kept: Vec<Instance> = loc
            .instances
            .iter()
            .filter(|x| {
                if x.span > cfg.max_region_len {
                    return false;
                }
                let too_long = mode_span > 0
                    && x.span as f64 > cfg.anomaly_span_mult * mode_span as f64;
                if too_long && !x.is_backbone && x.support < low_thr {
                    return false;
                }
                true
            })
            .cloned()
            .collect();
        if !kept.is_empty() {
            loc.instances = kept;
            loc.lo = loc.instances.iter().map(|x| x.ms).min().unwrap_or(loc.lo);
            loc.hi = loc.instances.iter().map(|x| x.me).max().unwrap_or(loc.hi);
            if !loc.instances.iter().any(|x| x.ms == loc.seed_ms && x.me == loc.seed_me) {
                loc.seed_ms = loc.instances[0].ms;
                loc.seed_me = loc.instances[0].me;
            }
        }
    }
    loci.retain(|l| !l.instances.is_empty());
    loci.sort_by(|a, b| {
        (a.lo, a.hi, a.seed_ms, a.seed_me).cmp(&(b.lo, b.hi, b.seed_ms, b.seed_me))
    });
    loci
}

fn build_loci(
    catalog: &[CatalogMember],
    n_inserts: usize,
    cfg: &CatalogConfig,
) -> Vec<LocusData> {
    let mut instances: Vec<Instance> = Vec::new();
    for (ai, mem) in catalog.iter().enumerate() {
        let Ok(hits) =
            ssr::find_ssr_hits_v09_min_copies(&mem.seq, cfg.min_repeat_copies)
        else {
            continue;
        };
        let regs = flank::parse_regions_from_hits(&hits, cfg.min_ssr_len, cfg.hit_merge_gap);
        let qlen = mem.seq.len();
        for rg in regs {
            let s = rg.start.min(qlen);
            let e = rg.end.min(qlen);
            let (mut ms, mut me) = (mem.q2t[s], mem.q2t[e]);
            if me < ms {
                std::mem::swap(&mut ms, &mut me);
            }
            instances.push(Instance {
                allele: ai,
                start: rg.start,
                end: rg.end,
                span: rg.span,
                unit: rg.unit,
                motifs: rg.motifs,
                motif_norms: rg.motif_norms.join(";"),
                support: mem.support,
                is_backbone: mem.is_backbone,
                ms,
                me,
            });
        }
    }
    let raw_loci = merge_loci(instances, cfg);
    let backbone = &catalog[0].seq;
    let mut out = Vec::new();
    for (li, loc) in raw_loci.into_iter().enumerate() {
        let _ = li;
        let mut by_allele: BTreeMap<usize, Instance> = BTreeMap::new();
        for x in &loc.instances {
            let replace = match by_allele.get(&x.allele) {
                None => true,
                Some(cur) => (x.span, x.support) > (cur.span, cur.support),
            };
            if replace {
                by_allele.insert(x.allele, x.clone());
            }
        }
        let bb_insts: Vec<&Instance> = loc.instances.iter().filter(|x| x.is_backbone).collect();
        let (rep, tmpl_ai): (Instance, usize) = if let Some(&_first) = bb_insts.first() {
            // max by (span, -start)
            let mut best = bb_insts[0];
            for &x in bb_insts.iter().skip(1) {
                if x.span > best.span || (x.span == best.span && x.start < best.start) {
                    best = x;
                }
            }
            (best.clone(), 0usize)
        } else {
            let rel_thr = (0.02 * n_inserts as f64).max(3.0);
            let rel: Vec<&Instance> = loc
                .instances
                .iter()
                .filter(|x| x.support as f64 >= rel_thr)
                .collect();
            let pool: Vec<&Instance> = if !rel.is_empty() {
                rel
            } else {
                loc.instances.iter().collect()
            };
            let mut best = pool[0];
            for &x in pool.iter().skip(1) {
                if (x.support, x.span) > (best.support, best.span) {
                    best = x;
                }
            }
            (best.clone(), best.allele)
        };
        let unit = if rep.unit > 0 { rep.unit } else { 3 };
        let span = rep.span;
        let tmpl_start = rep.start;
        let tmpl_end = rep.end;

        // Cross-allele flank precision features are computed over reliable
        // catalog alleles (support >= max(10, 0.05 * n_used)) so low-support
        // sequencing-error variants do not destabilise the run-local gate.
        // When no allele reaches that threshold, fall back to all alleles.
        let feat_rel_thr = (cfg.flank_feature_min_frac * n_inserts as f64)
            .max(cfg.flank_feature_min_support);
        let mut feat_alleles: Vec<(&usize, &Instance)> = by_allele
            .iter()
            .filter(|(_, x)| x.support as f64 >= feat_rel_thr)
            .collect();
        if feat_alleles.is_empty() {
            feat_alleles = by_allele.iter().collect();
        }
        let win = cfg.lcs_lcp_flank_bp;
        let mut left_flanks: Vec<String> = Vec::new();
        let mut right_flanks: Vec<String> = Vec::new();
        let mut left_adj: Vec<String> = Vec::new();
        let mut right_adj: Vec<String> = Vec::new();
        let mut allele_regs: BTreeMap<usize, AlleleReg> = BTreeMap::new();
        for (&ai, x) in &by_allele {
            allele_regs.insert(
                ai,
                AlleleReg {
                    start: x.start,
                    end: x.end,
                    span: x.span,
                    unit: x.unit,
                    motifs: x.motifs.clone(),
                },
            );
        }
        for (&ai, x) in &feat_alleles {
            let aseq = &catalog[ai].seq;
            let st = x.start.min(aseq.len());
            let en = x.end.min(aseq.len());
            let lstart = st.saturating_sub(win);
            let lf = aseq.get(lstart..st).unwrap_or("").to_string();
            let rend = aseq.len().min(en.saturating_add(win));
            let rf = aseq.get(en..rend).unwrap_or("").to_string();
            let ladj_start = lf.len().saturating_sub(cfg.boundary_specific_window);
            left_adj.push(lf.get(ladj_start..).unwrap_or("").to_string());
            let radj_end = rf.len().min(cfg.boundary_specific_window);
            right_adj.push(rf.get(..radj_end).unwrap_or("").to_string());
            left_flanks.push(lf);
            right_flanks.push(rf);
        }
        let lf_refs: Vec<&str> = left_flanks.iter().map(|s| s.as_str()).collect();
        let rf_refs: Vec<&str> = right_flanks.iter().map(|s| s.as_str()).collect();
        let lcs = unique_kmer::lcs_len(&lf_refs);
        let lcp = unique_kmer::lcp_len(&rf_refs);
        let max_left_flank_len = left_flanks.iter().map(|s| s.len()).max().unwrap_or(0);
        let max_right_flank_len = right_flanks.iter().map(|s| s.len()).max().unwrap_or(0);
        let low_public_flank = (lcs < cfg.min_public_flank
            && max_left_flank_len >= cfg.min_public_flank)
            || (lcp < cfg.min_public_flank && max_right_flank_len >= cfg.min_public_flank);
        let compound_instability = feat_alleles.len() == 2 && {
            let a = feat_alleles[0].1;
            let b = feat_alleles[1].1;
            let compound = |m: &str| m.contains(';') || m.contains(',');
            a.span.abs_diff(b.span) == 1 && (compound(&a.motifs) || compound(&b.motifs))
        };
        let groups = unique_kmer::distinct_boundary_groups(
            &lf_refs,
            &rf_refs,
            cfg.boundary_specific_window,
        );
        let bb_lf = if !bb_insts.is_empty() {
            let st = rep.start.min(backbone.len());
            let lstart = st.saturating_sub(win);
            backbone.get(lstart..st).unwrap_or("").to_string()
        } else {
            String::new()
        };
        let bb_rf = if !bb_insts.is_empty() {
            let en = rep.end.min(backbone.len());
            let rend = backbone.len().min(en.saturating_add(win));
            backbone.get(en..rend).unwrap_or("").to_string()
        } else {
            String::new()
        };
        let (unique_k_left, unique_km_left, unique_k_right, unique_km_right) =
            if !bb_insts.is_empty() {
                let (kl, kml) = match unique_kmer::minimal_unique_kmer(
                    backbone,
                    rep.start.min(backbone.len()),
                    KmerSide::Left,
                    cfg.unique_k_min,
                    cfg.unique_k_max,
                ) {
                    Some((k, km)) => (Some(k), km),
                    None => (None, String::new()),
                };
                let (kr, kmr) = match unique_kmer::minimal_unique_kmer(
                    backbone,
                    rep.end.min(backbone.len()),
                    KmerSide::Right,
                    cfg.unique_k_min,
                    cfg.unique_k_max,
                ) {
                    Some((k, km)) => (Some(k), km),
                    None => (None, String::new()),
                };
                (kl, kml, kr, kmr)
            } else {
                (None, String::new(), None, String::new())
            };
        let n_alleles_with_region = by_allele.len();
        out.push(LocusData {
            seed_ms: loc.seed_ms,
            seed_me: loc.seed_me,
            lo: loc.lo,
            hi: loc.hi,
            instances: loc.instances.clone(),
            rep: rep.clone(),
            tmpl_ai,
            unit,
            span,
            motifs: rep.motifs.clone(),
            motif_norms: rep.motif_norms.clone(),
            tmpl_start,
            tmpl_end,
            allele_regs,
            by_allele,
            lcs_len: lcs,
            lcp_len: lcp,
            low_public_flank,
            compound_instability,
            n_boundary_groups: groups,
            n_alleles_with_region,
            boundary_allele_specific: groups > 1,
            left_flank_bb: bb_lf,
            right_flank_bb: bb_rf,
            left_flank_cat: left_flanks.first().cloned().unwrap_or_default(),
            right_flank_cat: right_flanks.first().cloned().unwrap_or_default(),
            unique_k_left,
            unique_km_left,
            unique_k_right,
            unique_km_right,
            left_kmer_hit_frac: 0.0,
            left_kmer_unique_frac: 0.0,
            right_kmer_hit_frac: 0.0,
            right_kmer_unique_frac: 0.0,
            counts: BTreeMap::new(),
            n_missing: 0,
            n_obs: 0,
        });
    }
    out
}

// ---------------------------------------------------------------------------
// Measurement
// ---------------------------------------------------------------------------

fn map_coords(
    tmap: &HashMap<usize, usize>,
    s: usize,
    e: usize,
    seq_len: usize,
    loc_start: usize,
    read_len: usize,
) -> Option<(usize, usize)> {
    let mut qs = tmap.get(&s).copied();
    let mut qe = tmap.get(&e).copied();
    if qs.is_none() && s == loc_start {
        qs = Some(0);
    }
    if qe.is_none() && e == loc_start + seq_len {
        qe = Some(read_len);
    }
    match (qs, qe) {
        (Some(a), Some(b)) => Some((a, b)),
        _ => None,
    }
}

fn tract_best_span(read_regs: &[flank::Reg], qs: i64, qe: i64) -> Option<i32> {
    let mut best_ov: i64 = 0;
    let mut best_span: Option<usize> = None;
    for rr in read_regs {
        let ov = qe.min(rr.end as i64) - qs.max(rr.start as i64);
        let better = ov > best_ov
            || (ov == best_ov && ov > 0 && best_span.is_none_or(|bs| rr.span > bs));
        if better {
            best_ov = ov;
            best_span = Some(rr.span);
        }
    }
    if best_ov > 0 {
        best_span.map(|s| s as i32)
    } else {
        None
    }
}

fn measure_catalog(
    catalog: &[CatalogMember],
    loci: &mut [LocusData],
    inserts: &[String],
    cfg: &CatalogConfig,
) -> BTreeMap<Vec<i32>, u64> {
    let mut vec_counts: BTreeMap<Vec<i32>, u64> = BTreeMap::new();
    if loci.is_empty() || inserts.is_empty() {
        return vec_counts;
    }
    let mode = cfg.measure_mode;
    let tract_here = matches!(
        mode,
        CatalogMeasureMode::Tract | CatalogMeasureMode::AlleleTemplateTract
    );
    let allele_tmpl_mode = matches!(mode, CatalogMeasureMode::AlleleTemplateTract);
    let norm_cfg = NormalizeConfig::default();

    let read_regs_all: Vec<Vec<flank::Reg>> = if tract_here {
        let mut cache: HashMap<&str, Vec<flank::Reg>> = HashMap::new();
        let mut out = Vec::with_capacity(inserts.len());
        for ins in inserts {
            if let Some(regs) = cache.get(ins.as_str()) {
                out.push(regs.clone());
            } else {
                let regs = match ssr::find_ssr_hits_v09_min_copies(ins, cfg.min_repeat_copies) {
                    Ok(hits) => {
                        flank::parse_regions_from_hits(&hits, cfg.min_ssr_len, cfg.hit_merge_gap)
                    }
                    Err(_) => Vec::new(),
                };
                cache.insert(ins.as_str(), regs.clone());
                out.push(regs);
            }
        }
        out
    } else {
        Vec::new()
    };

    let tmpl_ids: Vec<usize> = if allele_tmpl_mode {
        let max_sup = catalog.iter().map(|m| m.support).max().unwrap_or(0);
        let thr = cfg
            .backbone_min_support
            .max(cfg.allele_tmpl_support_frac * max_sup as f64);
        let mut cand: Vec<usize> = catalog
            .iter()
            .enumerate()
            .filter(|(ai, m)| {
                m.support as f64 >= thr && loci.iter().all(|sp| sp.allele_regs.contains_key(ai))
            })
            .map(|(ai, _)| ai)
            .collect();
        cand.sort_by(|&a, &b| {
            catalog[b]
                .support
                .cmp(&catalog[a].support)
                .then_with(|| a.cmp(&b))
        });
        let mut ids: Vec<usize> = cand.into_iter().take(cfg.max_templates).collect();
        if !ids.contains(&0) {
            ids.insert(0, 0);
            ids.truncate(cfg.max_templates);
        }
        ids
    } else {
        let set: BTreeSet<usize> = loci.iter().map(|sp| sp.tmpl_ai).collect();
        set.into_iter().collect()
    };
    let mut by_tmpl: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, sp) in loci.iter().enumerate() {
        by_tmpl.entry(sp.tmpl_ai).or_default().push(i);
    }

    for (ri, ins) in inserts.iter().enumerate() {
        let read_regs: &[flank::Reg] = if tract_here {
            &read_regs_all[ri]
        } else {
            &[]
        };
        let read_len = ins.len();
        let mut vals: Vec<Option<i32>> = vec![None; loci.len()];
        let mut ok_all = true;

        if allele_tmpl_mode {
            let mut best_key: Option<(i64, i64, usize)> = None;
            let mut best_ai: Option<usize> = None;
            let mut best_cigar = String::new();
            let mut best_loc_start = 0usize;
            let mut best_seq_len = 0usize;
            for &ai in &tmpl_ids {
                let seq_t = &catalog[ai].seq;
                if let Some((edit, loc_start, cigar)) = align_hw_path(ins, seq_t) {
                    let key = (edit, -(catalog[ai].support as i64), ai);
                    if best_key.is_none_or(|bk| key < bk) {
                        best_key = Some(key);
                        best_ai = Some(ai);
                        best_cigar = cigar;
                        best_loc_start = loc_start;
                        best_seq_len = seq_t.len();
                    }
                }
            }
            let Some(ba) = best_ai else {
                for sp in loci.iter_mut() {
                    sp.n_missing += 1;
                }
                continue;
            };
            let best_tmap = t_to_q_map(&best_cigar, best_loc_start);
            let mut needed_fai: Vec<usize> = loci
                .iter()
                .filter(|sp| !sp.allele_regs.contains_key(&ba))
                .map(|sp| sp.tmpl_ai)
                .collect();
            needed_fai.sort_unstable();
            needed_fai.dedup();
            let mut fb_maps: HashMap<usize, Option<(HashMap<usize, usize>, usize, usize)>> =
                HashMap::new();
            for fai in needed_fai {
                let seq_f = &catalog[fai].seq;
                let fb = align_hw_path(ins, seq_f)
                    .map(|(_, ls, cigar)| (t_to_q_map(&cigar, ls), seq_f.len(), ls));
                fb_maps.insert(fai, fb);
            }
            for sp_idx in 0..loci.len() {
                let computed: Option<i32> = {
                    let sp = &loci[sp_idx];
                    let coords: Option<(usize, usize)> =
                        if let Some(reg) = sp.allele_regs.get(&ba) {
                            map_coords(
                                &best_tmap,
                                reg.start,
                                reg.end,
                                best_seq_len,
                                best_loc_start,
                                read_len,
                            )
                        } else if let Some(Some((tmap, seq_len, loc_start))) =
                            fb_maps.get(&sp.tmpl_ai)
                        {
                            map_coords(
                                tmap,
                                sp.tmpl_start,
                                sp.tmpl_end,
                                *seq_len,
                                *loc_start,
                                read_len,
                            )
                        } else {
                            None
                        };
                    match coords {
                        None => None,
                        Some((qs, qe)) => {
                            let diff = qe as i64 - qs as i64;
                            if !(0..=cfg.max_region_len as i64).contains(&diff) {
                                None
                            } else {
                                let mut d = diff as i32;
                                if tract_here {
                                    if let Some(bs) =
                                        tract_best_span(read_regs, qs as i64, qe as i64)
                                    {
                                        d = bs;
                                    }
                                }
                                Some(d)
                            }
                        }
                    }
                };
                match computed {
                    Some(d) => {
                        let spm = &mut loci[sp_idx];
                        *spm.counts.entry(d).or_insert(0) += 1;
                        spm.n_obs += 1;
                        vals[sp_idx] = Some(d);
                    }
                    None => {
                        loci[sp_idx].n_missing += 1;
                        ok_all = false;
                    }
                }
            }
        } else {
            for &ai in &tmpl_ids {
                let seq_t = &catalog[ai].seq;
                let aligned = align_hw_path(ins, seq_t);
                let Some((_, loc_start, cigar)) = aligned else {
                    for &si in by_tmpl.get(&ai).map(|v| v.as_slice()).unwrap_or(&[]) {
                        loci[si].n_missing += 1;
                        vals[si] = None;
                    }
                    ok_all = false;
                    continue;
                };
                let tmap = t_to_q_map(&cigar, loc_start);
                let seq_len = seq_t.len();
                for &si in by_tmpl.get(&ai).map(|v| v.as_slice()).unwrap_or(&[]) {
                    let (s, e, motifs, unit) = {
                        let sp = &loci[si];
                        (sp.tmpl_start, sp.tmpl_end, sp.motifs.clone(), sp.unit)
                    };
                    let computed: Option<i32> =
                        match map_coords(&tmap, s, e, seq_len, loc_start, read_len) {
                            None => None,
                            Some((qs, qe)) => {
                                let diff = qe as i64 - qs as i64;
                                if !(0..=cfg.max_region_len as i64).contains(&diff) {
                                    None
                                } else {
                                    let mut d = diff as i32;
                                    if matches!(
                                        mode,
                                        CatalogMeasureMode::CigarNorm | CatalogMeasureMode::Tract
                                    ) {
                                        if let Some(nd) = normalize::normalize_read_len(
                                            ins.as_bytes(),
                                            qs as i64,
                                            qe as i64,
                                            &motifs,
                                            unit,
                                            &norm_cfg,
                                        ) {
                                            d = nd;
                                        }
                                    }
                                    if tract_here {
                                        if let Some(bs) =
                                            tract_best_span(read_regs, qs as i64, qe as i64)
                                        {
                                            d = bs;
                                        }
                                    }
                                    Some(d)
                                }
                            }
                        };
                    match computed {
                        Some(d) => {
                            let spm = &mut loci[si];
                            *spm.counts.entry(d).or_insert(0) += 1;
                            spm.n_obs += 1;
                            vals[si] = Some(d);
                        }
                        None => {
                            loci[si].n_missing += 1;
                            ok_all = false;
                        }
                    }
                }
            }
        }
        if loci.len() > 1 && ok_all && vals.iter().all(|v| v.is_some()) {
            let key: Vec<i32> = vals.iter().map(|v| v.unwrap()).collect();
            *vec_counts.entry(key).or_insert(0) += 1;
        }
    }

    for sp in loci.iter_mut() {
        if !sp.unique_km_left.is_empty() {
            let (h, u) = unique_kmer::kmer_read_stats(inserts, &sp.unique_km_left);
            sp.left_kmer_hit_frac = h;
            sp.left_kmer_unique_frac = u;
        }
        if !sp.unique_km_right.is_empty() {
            let (h, u) = unique_kmer::kmer_read_stats(inserts, &sp.unique_km_right);
            sp.right_kmer_hit_frac = h;
            sp.right_kmer_unique_frac = u;
        }
    }
    vec_counts
}

// ---------------------------------------------------------------------------
// Flank rows
// ---------------------------------------------------------------------------

fn flank_25(
    template_seq: &str,
    start: usize,
    end: usize,
    ext: &str,
    shift: usize,
) -> (String, String) {
    let ts = start.min(template_seq.len());
    let te = end.min(template_seq.len());
    let ms = shift + ts;
    let me = shift + te;
    let lstart = ms.saturating_sub(25);
    let left = ext.get(lstart..ms).unwrap_or("").to_string();
    let rend = ext.len().min(me.saturating_add(25));
    let right = ext.get(me..rend).unwrap_or("").to_string();
    (left, right)
}

fn extended_template(
    tmpl_seq: &str,
    pair: Option<&PrimerPair>,
    used_primers: bool,
) -> (String, usize) {
    if used_primers {
        if let Some(p) = pair {
            return (
                format!("{}{}{}", p.fwd, tmpl_seq, p.rc_rev),
                p.fwd.len(),
            );
        }
    }
    (tmpl_seq.to_string(), 0)
}

fn homology_against_backbone(backbone: &str, left: &str, right: &str) -> (bool, f64, f64) {
    if left.len() < 15 || right.len() < 15 || backbone.is_empty() {
        return (true, 1.0, 1.0);
    }
    let l15 = &left[left.len() - 15..];
    let r15 = &right[..15];
    let (lp, lid) = flank::best_global_match(backbone, l15, 0);
    let min_pos = lp.map(|p| p + l15.len()).unwrap_or(0);
    let (rp, rid) = flank::best_global_match(backbone, r15, min_pos);
    let ok = lp.is_some() && rp.is_some() && lid >= 0.75 && rid >= 0.75;
    (ok, lid, rid)
}

#[allow(clippy::too_many_arguments)]
fn make_flank_row(
    barcode: &str,
    primer: &str,
    region_id: String,
    left: String,
    right: String,
    span: usize,
    unit: usize,
    motifs: &str,
    motif_norms: &str,
    counts: &BTreeMap<i32, u64>,
    n_obs: u64,
    _n_missing: u64,
    n_raw_reads: usize,
    n_used_reads: usize,
    seed_ms: usize,
    seed_me: usize,
    lo: usize,
    hi: usize,
    max_span: usize,
    n_instances: usize,
    n_reliable: usize,
    ref_detected: bool,
    flank_source: &str,
    backbone: &str,
    template_seq: &str,
    tmpl_start: usize,
    tmpl_end: usize,
) -> FlankRow {
    let (mut top_len, mut top_cnt) = (0i32, 0u64);
    for (&l, &c) in counts {
        if c > top_cnt || (c == top_cnt && l < top_len) {
            top_cnt = c;
            top_len = l;
        }
    }
    let denom = n_raw_reads.max(1) as f64;
    let used = n_used_reads.max(1) as f64;
    let support_frac = top_cnt as f64 / used;
    let obs_frac = n_obs as f64 / denom;
    let cluster_frac = top_cnt as f64 / denom;
    let purity = normalize::template_region_purity(
        template_seq.as_bytes(),
        tmpl_start.min(template_seq.len()),
        tmpl_end.min(template_seq.len()),
        motifs,
        unit,
    );
    let (homology_ok, hom_l, hom_r) = if flank_source == "catalog_ref" {
        (true, 1.0, 1.0)
    } else {
        homology_against_backbone(backbone, &left, &right)
    };
    let mut row = FlankRow::blank(barcode, primer);
    row.region_id = region_id;
    row.left_flank = left.clone();
    row.right_flank = right.clone();
    row.support = top_cnt.to_string();
    row.support_frac = format!("{:.4}", support_frac);
    row.unit = unit.to_string();
    row.motif = motifs.to_string();
    row.n_reads = n_raw_reads.to_string();
    row.anchor_support_reads = n_obs.to_string();
    row.anchor_frac = format!("{:.4}", obs_frac);
    row.repeat_support_reads = n_obs.to_string();
    row.repeat_frac = format!("{:.4}", obs_frac);
    row.max_inter_purity = format!("{:.3}", purity);
    row.cluster_support = top_cnt.to_string();
    row.cluster_reads = n_obs.to_string();
    row.cluster_frac = format!("{:.4}", cluster_frac);
    row.n_instances = n_instances.to_string();
    row.n_reliable_instances = n_reliable.to_string();
    row.mode_detected = if ref_detected { "1" } else { "0" }.to_string();
    row.ref_detected = if ref_detected { "1" } else { "0" }.to_string();
    row.is_hard_candidate = if ref_detected { "0" } else { "1" }.to_string();
    row.flank_source = flank_source.to_string();
    row.flank_len_l = left.len().to_string();
    row.flank_len_r = right.len().to_string();
    row.homology_ok = if homology_ok { "1" } else { "0" }.to_string();
    row.homology_l = format!("{:.2}", hom_l);
    row.homology_r = format!("{:.2}", hom_r);
    row.locus_ms = seed_ms.to_string();
    row.locus_me = seed_me.to_string();
    row.locus_lo = lo.to_string();
    row.locus_hi = hi.to_string();
    row.max_span = max_span.to_string();
    row.rep_span = span.to_string();
    row.span = span.to_string();
    row.motif_norms = motif_norms.to_string();
    row
}

fn build_flank_rows(
    barcode: &str,
    primer: &str,
    catalog: &[CatalogMember],
    loci: &[LocusData],
    n_raw_reads: usize,
    n_used_reads: usize,
    pair: Option<&PrimerPair>,
    used_primers: bool,
    cfg: &CatalogConfig,
    branch_flanks: bool,
) -> Vec<FlankRow> {
    let mut rows = Vec::new();
    for (li, sp) in loci.iter().enumerate() {
        let tmpl_seq = &catalog[sp.tmpl_ai].seq;
        let (ext, shift) = extended_template(tmpl_seq, pair, used_primers);
        let (left, right) = flank_25(tmpl_seq, sp.tmpl_start, sp.tmpl_end, &ext, shift);
        if left.len() < cfg.min_flank_len || right.len() < cfg.min_flank_len {
            continue;
        }
        let ref_detected = sp.instances.iter().any(|x| x.is_backbone);
        let n_reliable = sp
            .instances
            .iter()
            .filter(|x| x.support as f64 >= (0.02 * n_used_reads as f64).max(3.0))
            .count();
        let max_span = sp.instances.iter().map(|x| x.span).max().unwrap_or(0);
        let source = if sp.tmpl_ai == 0 && sp.rep.is_backbone {
            "catalog_ref"
        } else {
            "catalog_allele"
        };
        rows.push(make_flank_row(
            barcode,
            primer,
            format!("{}_l{}", primer, li),
            left,
            right,
            sp.span,
            sp.unit,
            &sp.motifs,
            &sp.motif_norms,
            &sp.counts,
            sp.n_obs,
            sp.n_missing,
            n_raw_reads,
            n_used_reads,
            sp.seed_ms,
            sp.seed_me,
            sp.lo,
            sp.hi,
            max_span,
            sp.instances.len(),
            n_reliable,
            ref_detected,
            source,
            &catalog[0].seq,
            tmpl_seq,
            sp.tmpl_start,
            sp.tmpl_end,
        ));
        if branch_flanks && sp.boundary_allele_specific {
            for (&ai, x) in &sp.by_allele {
                if ai == sp.tmpl_ai && x.start == sp.tmpl_start && x.end == sp.tmpl_end {
                    continue;
                }
                let aseq = &catalog[ai].seq;
                let (aext, ashift) = extended_template(aseq, pair, used_primers);
                let (al, ar) = flank_25(aseq, x.start, x.end, &aext, ashift);
                if al.len() < cfg.min_flank_len || ar.len() < cfg.min_flank_len {
                    continue;
                }
                rows.push(make_flank_row(
                    barcode,
                    primer,
                    format!("{}_l{}_a{}", primer, li, ai),
                    al,
                    ar,
                    x.span,
                    x.unit,
                    &x.motifs,
                    &x.motif_norms,
                    &sp.counts,
                    sp.n_obs,
                    sp.n_missing,
                    n_raw_reads,
                    n_used_reads,
                    sp.seed_ms,
                    sp.seed_me,
                    sp.lo,
                    sp.hi,
                    max_span,
                    sp.instances.len(),
                    n_reliable,
                    ref_detected,
                    "catalog_branch",
                    &catalog[0].seq,
                    aseq,
                    x.start,
                    x.end,
                ));
            }
        }
    }
    rows
}

// ---------------------------------------------------------------------------
// Diagnostics (sidecar JSONL)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct MemberDiag {
    pub seq_len: usize,
    pub support: usize,
    pub is_backbone: bool,
    pub edit_distance: usize,
}

#[derive(Clone, Debug)]
pub struct LocusDiag {
    pub idx: usize,
    pub span: usize,
    pub unit: usize,
    pub motifs: String,
    pub template_idx: usize,
    pub template_source: String,
    pub locus_lo: usize,
    pub locus_hi: usize,
    pub lcs_len: usize,
    pub lcp_len: usize,
    pub low_public_flank: bool,
    pub compound_instability: bool,
    pub boundary_groups: usize,
    pub n_alleles_with_region: usize,
    pub boundary_allele_specific: bool,
    pub unique_k_left: Option<usize>,
    pub unique_k_right: Option<usize>,
    pub unique_km_left: String,
    pub unique_km_right: String,
    pub left_kmer_hit_frac: f64,
    pub left_kmer_unique_frac: f64,
    pub right_kmer_hit_frac: f64,
    pub right_kmer_unique_frac: f64,
    pub allele_regions: Vec<(usize, AlleleReg)>,
    pub n_obs: u64,
    pub n_missing: u64,
}

#[derive(Clone, Debug)]
pub struct CatalogDiagnostics {
    pub barcode: String,
    pub primer: String,
    pub gate: String,
    pub chosen: String,
    pub gate_reason: String,
    pub n_reads_raw: usize,
    pub n_reads_used: usize,
    pub n_trimmed: usize,
    pub primer_mode: String,
    pub backbone_len: usize,
    pub mode_len: usize,
    pub n_catalog: usize,
    pub catalog_support_frac: f64,
    pub n_loci: usize,
    pub min_lcs_len: usize,
    pub min_lcp_len: usize,
    pub boundary_allele_specific: bool,
    pub low_public_flank: bool,
    pub compound_instability: bool,
    pub members: Vec<MemberDiag>,
    pub loci: Vec<LocusDiag>,
}

pub struct CatalogAmpliconResult {
    pub measurement: LocusMeasurement,
    pub flanks: Vec<FlankRow>,
    pub diag: CatalogDiagnostics,
    pub n_loci: usize,
    pub min_lcs_len: usize,
    pub min_lcp_len: usize,
    pub any_boundary_specific: bool,
    pub any_low_public_flank: bool,
    pub any_compound_instability: bool,
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

fn fmt_opt(opt: Option<usize>) -> String {
    match opt {
        Some(v) => v.to_string(),
        None => "-1".to_string(),
    }
}

/// Write catalog sidecar diagnostics as JSON Lines, sorted by (barcode, primer).
pub fn write_catalog_diagnostics(path: &Path, records: &[CatalogDiagnostics]) -> Result<()> {
    let file = File::create(path).with_context(|| format!("create {}", path.display()))?;
    let mut w = BufWriter::new(file);
    let mut sorted: Vec<&CatalogDiagnostics> = records.iter().collect();
    sorted.sort_by(|a, b| {
        (a.barcode.as_str(), a.primer.as_str()).cmp(&(b.barcode.as_str(), b.primer.as_str()))
    });
    for d in sorted {
        write!(
            w,
            "{{\"barcode\":\"{}\",\"primer\":\"{}\",\"gate\":\"{}\",\"chosen\":\"{}\",\"gate_reason\":\"{}\",",
            json_escape(&d.barcode),
            json_escape(&d.primer),
            json_escape(&d.gate),
            json_escape(&d.chosen),
            json_escape(&d.gate_reason)
        )?;
        write!(
            w,
            "\"n_reads_raw\":{},\"n_reads_used\":{},\"n_trimmed\":{},\"primer_mode\":\"{}\",\"backbone_len\":{},\"mode_len\":{},\"n_catalog\":{},\"catalog_support_frac\":{:.4},\"n_loci\":{},\"min_lcs_len\":{},\"min_lcp_len\":{},\"boundary_allele_specific\":{},\"low_public_flank\":{},\"compound_instability\":{},",
            d.n_reads_raw,
            d.n_reads_used,
            d.n_trimmed,
            json_escape(&d.primer_mode),
            d.backbone_len,
            d.mode_len,
            d.n_catalog,
            d.catalog_support_frac,
            d.n_loci,
            d.min_lcs_len,
            d.min_lcp_len,
            if d.boundary_allele_specific { 1 } else { 0 },
            if d.low_public_flank { 1 } else { 0 },
            if d.compound_instability { 1 } else { 0 }
        )?;
        write!(w, "\"catalog_members\":[")?;
        for (i, m) in d.members.iter().enumerate() {
            if i > 0 {
                write!(w, ",")?;
            }
            write!(
                w,
                "{{\"seq_len\":{},\"support\":{},\"is_backbone\":{},\"edit_distance\":{}}}",
                m.seq_len,
                m.support,
                if m.is_backbone { 1 } else { 0 },
                m.edit_distance
            )?;
        }
        write!(w, "],\"regions\":[")?;
        for (i, r) in d.loci.iter().enumerate() {
            if i > 0 {
                write!(w, ",")?;
            }
            write!(
                w,
                "{{\"idx\":{},\"span\":{},\"unit\":{},\"motifs\":\"{}\",\"template_idx\":{},\"template_source\":\"{}\",\"locus_lo\":{},\"locus_hi\":{},\"lcs_len\":{},\"lcp_len\":{},\"low_public_flank\":{},\"compound_instability\":{},\"boundary_groups\":{},\"n_alleles_with_region\":{},\"boundary_allele_specific\":{},\"unique_k_left\":{},\"unique_k_right\":{},\"unique_km_left\":\"{}\",\"unique_km_right\":\"{}\",\"left_kmer_hit_frac\":{:.4},\"left_kmer_unique_frac\":{:.4},\"right_kmer_hit_frac\":{:.4},\"right_kmer_unique_frac\":{:.4},\"n_obs\":{},\"n_missing\":{},\"allele_regions\":{{",
                r.idx,
                r.span,
                r.unit,
                json_escape(&r.motifs),
                r.template_idx,
                json_escape(&r.template_source),
                r.locus_lo,
                r.locus_hi,
                r.lcs_len,
                r.lcp_len,
                if r.low_public_flank { 1 } else { 0 },
                if r.compound_instability { 1 } else { 0 },
                r.boundary_groups,
                r.n_alleles_with_region,
                if r.boundary_allele_specific { 1 } else { 0 },
                fmt_opt(r.unique_k_left),
                fmt_opt(r.unique_k_right),
                json_escape(&r.unique_km_left),
                json_escape(&r.unique_km_right),
                r.left_kmer_hit_frac,
                r.left_kmer_unique_frac,
                r.right_kmer_hit_frac,
                r.right_kmer_unique_frac,
                r.n_obs,
                r.n_missing
            )?;
            for (j, (ai, reg)) in r.allele_regions.iter().enumerate() {
                if j > 0 {
                    write!(w, ",")?;
                }
                write!(
                    w,
                    "\"{}\":{{\"start\":{},\"end\":{},\"span\":{},\"unit\":{},\"motifs\":\"{}\"}}",
                    ai,
                    reg.start,
                    reg.end,
                    reg.span,
                    reg.unit,
                    json_escape(&reg.motifs)
                )?;
            }
            write!(w, "}}}}")?;
        }
        writeln!(w, "]}}")?;
    }
    w.flush()
        .with_context(|| format!("flush {}", path.display()))?;
    Ok(())
}

// ---------------------------------------------------------------------------
// Public per-amplicon entry point
// ---------------------------------------------------------------------------

/// Run the `prod_catalog_v1` catalog discovery + measurement for one amplicon.
/// Fully isolated: all state is local to this call.
pub fn discover_prod_catalog_v1(
    seqs: &[String],
    barcode: &str,
    primer: &str,
    primer_pair: Option<&PrimerPair>,
    cfg: &CatalogConfig,
    branch_flanks: bool,
) -> CatalogAmpliconResult {
    let raw_upper: Vec<String> = seqs.iter().map(|s| s.to_ascii_uppercase()).collect();
    let mut raw_len_counts: BTreeMap<usize, u64> = BTreeMap::new();
    for s in seqs {
        *raw_len_counts.entry(s.len()).or_insert(0) += 1;
    }
    let n_raw = raw_upper.len();

    let (inserts, n_trimmed, primer_mode_str, used_primers): (Vec<String>, usize, &str, bool) =
        match (cfg.primer_mode, primer_pair) {
            (PrimerMode::InsertOnly, _) | (_, None) => {
                (raw_upper.clone(), 0, "insert_only", false)
            }
            (PrimerMode::Auto, Some(pair)) => {
                let mut cache: HashMap<&str, Option<String>> = HashMap::new();
                let mut trimmed: Vec<String> = Vec::new();
                let mut n_trim = 0usize;
                for s in &raw_upper {
                    let t = if let Some(v) = cache.get(s.as_str()) {
                        v.clone()
                    } else {
                        let v = trim_read(
                            s,
                            &pair.fwd,
                            &pair.rc_rev,
                            cfg.primer_trim_max_edits,
                            cfg.primer_trim_slack,
                        );
                        cache.insert(s.as_str(), v.clone());
                        v
                    };
                    if let Some(t) = t {
                        n_trim += 1;
                        trimmed.push(t);
                    }
                }
                if !raw_upper.is_empty()
                    && (n_trim == 0 || (n_trim as f64) / (raw_upper.len() as f64) < 0.05)
                {
                    (raw_upper.clone(), 0, "insert_only", false)
                } else {
                    (trimmed, n_trim, "trimmed", true)
                }
            }
        };

    let template_len = if inserts.is_empty() {
        0
    } else {
        let mut lens: Vec<usize> = inserts.iter().map(|s| s.len()).collect();
        lens.sort_unstable();
        lens[lens.len() / 2]
    };
    let empty_measurement = |regions: Vec<RegionMeasurement>,
                             vec_counts: BTreeMap<Vec<i32>, u64>| LocusMeasurement {
        barcode: barcode.to_string(),
        primer: primer.to_string(),
        n_reads: n_raw as u64,
        template_len,
        raw_len_counts: raw_len_counts.clone(),
        regions,
        vec_counts,
    };

    let fallback_diag = |n_trimmed: usize, primer_mode_str: &str| CatalogDiagnostics {
        barcode: barcode.to_string(),
        primer: primer.to_string(),
        gate: String::new(),
        chosen: String::new(),
        gate_reason: String::new(),
        n_reads_raw: n_raw,
        n_reads_used: inserts.len(),
        n_trimmed,
        primer_mode: primer_mode_str.to_string(),
        backbone_len: 0,
        mode_len: 0,
        n_catalog: 0,
        catalog_support_frac: 0.0,
        n_loci: 0,
        min_lcs_len: 0,
        min_lcp_len: 0,
        boundary_allele_specific: false,
        low_public_flank: false,
        compound_instability: false,
        members: Vec::new(),
        loci: Vec::new(),
    };

    let Some(build) = build_catalog(&inserts, cfg) else {
        return CatalogAmpliconResult {
            measurement: empty_measurement(Vec::new(), BTreeMap::new()),
            flanks: Vec::new(),
            diag: fallback_diag(n_trimmed, primer_mode_str),
            n_loci: 0,
            min_lcs_len: 0,
            min_lcp_len: 0,
            any_boundary_specific: false,
            any_low_public_flank: false,
            any_compound_instability: false,
        };
    };

    let catalog = build.members;
    let mut loci = build_loci(&catalog, inserts.len(), cfg);
    let vec_counts = measure_catalog(&catalog, &mut loci, &inserts, cfg);

    let mut regions: Vec<RegionMeasurement> = Vec::with_capacity(loci.len());
    for (j, sp) in loci.iter().enumerate() {
        let lf_anchor = if sp.lcs_len > 0 && !sp.left_flank_cat.is_empty() {
            let n = sp.lcs_len.min(sp.left_flank_cat.len());
            sp.left_flank_cat[sp.left_flank_cat.len() - n..].to_string()
        } else {
            sp.left_flank_bb.clone()
        };
        let rf_anchor = if sp.lcp_len > 0 && !sp.right_flank_cat.is_empty() {
            let n = sp.lcp_len.min(sp.right_flank_cat.len());
            sp.right_flank_cat[..n].to_string()
        } else {
            sp.right_flank_bb.clone()
        };
        regions.push(RegionMeasurement {
            spec: RegionSpec {
                idx: j,
                start: 0,
                end: sp.span,
                span: sp.span,
                motifs: sp.motifs.clone(),
                unit: sp.unit,
                left_anchor: lf_anchor,
                right_anchor: rf_anchor,
                left_mode: AnchorMode::Anchor,
                right_mode: AnchorMode::Anchor,
                pad_l: 0,
                pad_r: 0,
                l_start_t: 0,
                r_start_t: 0,
            },
            k_left: 0,
            k_right: 0,
            counts_adj: sp.counts.clone(),
            counts_ext: sp.counts.clone(),
            counts_raw: sp.counts.clone(),
            counts: sp.counts.clone(),
            n_missing: sp.n_missing,
        });
    }
    let measurement = LocusMeasurement {
        barcode: barcode.to_string(),
        primer: primer.to_string(),
        n_reads: n_raw as u64,
        template_len,
        raw_len_counts,
        regions,
        vec_counts,
    };
    let flanks = build_flank_rows(
        barcode,
        primer,
        &catalog,
        &loci,
        n_raw,
        inserts.len(),
        primer_pair,
        used_primers,
        cfg,
        branch_flanks,
    );

    let min_lcs_len = loci.iter().map(|s| s.lcs_len).min().unwrap_or(0);
    let min_lcp_len = loci.iter().map(|s| s.lcp_len).min().unwrap_or(0);
    let any_boundary_specific = loci.iter().any(|s| s.boundary_allele_specific);
    let any_low_public_flank = loci.iter().any(|s| s.low_public_flank);
    let any_compound_instability = loci.iter().any(|s| s.compound_instability);
    let n_loci = loci.len();
    let support_sum: usize = catalog.iter().map(|m| m.support).sum();
    let diag = CatalogDiagnostics {
        barcode: barcode.to_string(),
        primer: primer.to_string(),
        gate: String::new(),
        chosen: String::new(),
        gate_reason: String::new(),
        n_reads_raw: n_raw,
        n_reads_used: inserts.len(),
        n_trimmed,
        primer_mode: primer_mode_str.to_string(),
        backbone_len: build.backbone.len(),
        mode_len: build.mode_len,
        n_catalog: catalog.len(),
        catalog_support_frac: if inserts.is_empty() {
            0.0
        } else {
            support_sum as f64 / inserts.len() as f64
        },
        n_loci,
        min_lcs_len,
        min_lcp_len,
        boundary_allele_specific: any_boundary_specific,
        low_public_flank: any_low_public_flank,
        compound_instability: any_compound_instability,
        members: catalog
            .iter()
            .map(|m| MemberDiag {
                seq_len: m.seq.len(),
                support: m.support,
                is_backbone: m.is_backbone,
                edit_distance: m.edit_distance,
            })
            .collect(),
        loci: loci
            .iter()
            .enumerate()
            .map(|(idx, sp)| LocusDiag {
                idx,
                span: sp.span,
                unit: sp.unit,
                motifs: sp.motifs.clone(),
                template_idx: sp.tmpl_ai,
                template_source: if sp.tmpl_ai == 0 && sp.rep.is_backbone {
                    "backbone".to_string()
                } else {
                    "allele".to_string()
                },
                locus_lo: sp.lo,
                locus_hi: sp.hi,
                lcs_len: sp.lcs_len,
                lcp_len: sp.lcp_len,
                low_public_flank: sp.low_public_flank,
                compound_instability: sp.compound_instability,
                boundary_groups: sp.n_boundary_groups,
                n_alleles_with_region: sp.n_alleles_with_region,
                boundary_allele_specific: sp.boundary_allele_specific,
                unique_k_left: sp.unique_k_left,
                unique_k_right: sp.unique_k_right,
                unique_km_left: sp.unique_km_left.clone(),
                unique_km_right: sp.unique_km_right.clone(),
                left_kmer_hit_frac: sp.left_kmer_hit_frac,
                left_kmer_unique_frac: sp.left_kmer_unique_frac,
                right_kmer_hit_frac: sp.right_kmer_hit_frac,
                right_kmer_unique_frac: sp.right_kmer_unique_frac,
                allele_regions: sp
                    .by_allele
                    .iter()
                    .map(|(&ai, _)| {
                        (
                            ai,
                            sp.allele_regs
                                .get(&ai)
                                .cloned()
                                .expect("by_allele entry has allele_regs"),
                        )
                    })
                    .collect(),
                n_obs: sp.n_obs,
                n_missing: sp.n_missing,
            })
            .collect(),
    };
    CatalogAmpliconResult {
        measurement,
        flanks,
        diag,
        n_loci,
        min_lcs_len,
        min_lcp_len,
        any_boundary_specific,
        any_low_public_flank,
        any_compound_instability,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const P_F: &str = "GCTAGTCATGCCAGTCAGTTAC";
    const P_R: &str = "CAGTACGTCAGTTGCAATGCC";
    const FLANK_L: &str = "GCTTAGCGATCCGTAGTCAGCAAGGTCCTA";
    const FLANK_R: &str = "CATGGTCAGCCATAGCTTGACCGTATCAGA";

    fn primer_pair() -> PrimerPair {
        PrimerPair {
            fwd: P_F.to_string(),
            rc_rev: reverse_complement(P_R),
        }
    }

    fn mutate(seq: &str, idx: usize, alt: u8) -> String {
        let mut b = seq.as_bytes().to_vec();
        assert_ne!(b[idx], alt);
        b[idx] = alt;
        String::from_utf8(b).unwrap()
    }

    fn flip(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        }
    }

    #[test]
    fn trim_read_handles_exact_and_near_exact_primers() {
        let pair = primer_pair();
        let insert = "GGGTTTCCCAAAGGGTTTCCCAAAGGGTTT";
        let read = format!("{P_F}{insert}{}", pair.rc_rev);
        let got = trim_read(&read, &pair.fwd, &pair.rc_rev, 3, 6).unwrap();
        assert_eq!(got, insert);

        // One mismatch inside the forward primer and one near the 3' end.
        let mut f2 = P_F.as_bytes().to_vec();
        f2[10] = flip(f2[10]);
        let f2 = String::from_utf8(f2).unwrap();
        let rc2 = mutate(&pair.rc_rev, pair.rc_rev.len() - 2, b'A');
        let read2 = format!("{f2}{insert}{rc2}");
        let got2 = trim_read(&read2, &pair.fwd, &pair.rc_rev, 3, 6).unwrap();
        assert_eq!(got2, insert);

        // Too many primer edits -> rejected.
        let mut fbad = P_F.as_bytes().to_vec();
        for i in [0, 4, 8, 12] {
            fbad[i] = flip(fbad[i]);
        }
        let fbad = String::from_utf8(fbad).unwrap();
        let read_bad = format!("{fbad}{insert}{}", pair.rc_rev);
        assert!(trim_read(&read_bad, &pair.fwd, &pair.rc_rev, 3, 6).is_none());

        // Random unrelated sequence -> rejected.
        assert!(trim_read(
            "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
            &pair.fwd,
            &pair.rc_rev,
            3,
            6
        )
        .is_none());

        // Insert shorter than 15 bp -> rejected.
        let short = format!("{P_F}ACGTT{}", pair.rc_rev);
        assert!(trim_read(&short, &pair.fwd, &pair.rc_rev, 3, 6).is_none());
    }

    #[test]
    fn cigar_boundary_mapping_matches_prototype_conventions() {
        assert_eq!(q_to_t_map("4=", 4, 4), vec![0, 1, 2, 3, 4]);
        // 2 matches, 2 target-only deletions, 2 matches.
        assert_eq!(q_to_t_map("2=2D2=", 4, 6), vec![0, 1, 2, 5, 6]);
        // 2 matches, 2 query-only insertions, 2 matches.
        assert_eq!(q_to_t_map("2=2I2=", 6, 4), vec![0, 1, 2, 2, 2, 3, 4]);
        let m = t_to_q_map("2=2I2=", 0);
        assert_eq!(m.get(&0), Some(&0));
        assert_eq!(m.get(&1), Some(&1));
        assert_eq!(m.get(&2), Some(&4));
        assert_eq!(m.get(&3), Some(&5));
        assert_eq!(m.get(&4), Some(&6));
        // Deletions advance target without consuming query.
        let d = t_to_q_map("2=2D2=", 5);
        assert_eq!(d.get(&5), Some(&0));
        assert_eq!(d.get(&6), Some(&1));
        assert_eq!(d.get(&7), Some(&2));
        assert_eq!(d.get(&8), Some(&2));
        assert_eq!(d.get(&9), Some(&2));
        assert_eq!(d.get(&10), Some(&3));
        assert_eq!(d.get(&11), Some(&4));
        assert_eq!(event_signature("2=1X3="), event_signature("2=1X3="));
        assert_ne!(event_signature("2=1X3="), event_signature("3=1X2="));
    }

    #[test]
    fn backbone_selection_prefers_longest_supported_in_band() {
        let cfg = CatalogConfig::default();
        let base = "A".repeat(100);
        let longer_supported = format!("{base}CCCC");
        let exact = vec![
            (base.clone(), 50usize),
            (longer_supported.clone(), 40usize),
            (format!("{base}GGGGGG"), 2usize),
        ];
        let (bb, mode_len) = choose_backbone(&exact, &cfg).unwrap();
        assert_eq!(bb, longer_supported);
        assert_eq!(mode_len, 100);

        // Tie on length -> lexicographically smallest sequence.
        let a = format!("A{}", "C".repeat(20));
        let b = format!("B{}", "A".repeat(20));
        let exact_tie = vec![(a.clone(), 30), (b.clone(), 30)];
        let (bb2, _) = choose_backbone(&exact_tie, &cfg).unwrap();
        assert_eq!(bb2, a);

        // Unsupported long outlier is not chosen.
        let outlier = "G".repeat(160);
        let exact_out = vec![(base.clone(), 50), (outlier, 3)];
        let (bb3, _) = choose_backbone(&exact_out, &cfg).unwrap();
        assert_eq!(bb3, base);
    }

    #[test]
    fn catalog_denoises_same_event_signature_variants() {
        let cfg = CatalogConfig {
            min_catalog_reads: 3,
            min_catalog_frac: 0.0,
            ..CatalogConfig::default()
        };
        let backbone = "GCTAGTCATGCCAGTCAGTTACTTTTGGGGCCCCAAAACGTACGTACGTAA".to_string();
        // Shorter true allele (4 bp deletion in the middle).
        let allele = format!(
            "{}{}{}",
            &backbone[..25],
            &backbone[29..],
            ""
        );
        // Two error variants with the same single-substitution CIGAR event
        // at the same position but different alt bases.
        let p = 12usize;
        let orig = backbone.as_bytes()[p];
        let alt1 = flip(orig);
        let alt2 = *[b'A', b'C', b'G', b'T']
            .iter()
            .find(|&&b| b != orig && b != alt1)
            .unwrap();
        let var1 = mutate(&backbone, p, alt1);
        let var2 = mutate(&backbone, p, alt2);
        let mut inserts: Vec<String> = Vec::new();
        inserts.extend(std::iter::repeat(backbone.clone()).take(30));
        inserts.extend(std::iter::repeat(allele.clone()).take(10));
        inserts.extend(std::iter::repeat(var1.clone()).take(2));
        inserts.extend(std::iter::repeat(var2.clone()).take(2));
        let build = build_catalog(&inserts, &cfg).unwrap();
        assert_eq!(build.backbone, backbone);
        assert_eq!(build.members.len(), 3);
        assert!(build.members[0].is_backbone);
        assert_eq!(build.members[0].support, 30);
        assert_eq!(build.members[1].seq, allele);
        assert_eq!(build.members[1].support, 10);
        // The two error variants collapse into one CIGAR-event-signature
        // member with summed multiplicity and lexicographic majority rep.
        assert_eq!(build.members[2].support, 4);
        assert_eq!(build.members[2].edit_distance, 1);
        let expected_rep = if var1 < var2 { var1 } else { var2 };
        assert_eq!(build.members[2].seq, expected_rep);
    }

    #[test]
    fn locus_merge_and_anomaly_guard() {
        let cfg = CatalogConfig::default();
        let mk = |allele: usize, ms: usize, me: usize, span: usize, support: usize, bb: bool| Instance {
            allele,
            start: ms,
            end: me,
            span,
            unit: 2,
            motifs: "ACx6".to_string(),
            motif_norms: "AC".to_string(),
            support,
            is_backbone: bb,
            ms,
            me,
        };
        let instances = vec![
            mk(0, 100, 112, 12, 50, true),
            mk(1, 102, 114, 12, 30, false),
            mk(2, 200, 212, 12, 10, false),
            mk(3, 100, 220, 120, 3, false),
        ];
        let loci = merge_loci(instances, &cfg);
        assert_eq!(loci.len(), 2);
        // The low-support 120 bp outlier (> 3x modal span 12) is dropped.
        assert!(loci.iter().all(|l| l.instances.iter().all(|x| x.span == 12)));
        assert_eq!(loci[0].instances.len(), 2);
        assert_eq!(loci[1].instances.len(), 1);
    }

    fn synthetic_inserts(primer_pair: &PrimerPair, reads_with_primers: bool) -> Vec<String> {
        let ssr_long = "ACACACACACACACAC"; // 16 bp, ACx8
        let ssr_short = "ACACACACACAC"; // 12 bp, ACx6
        let ins_long = format!("{FLANK_L}{ssr_long}{FLANK_R}");
        let ins_short = format!("{FLANK_L}{ssr_short}{FLANK_R}");
        let mut seqs = Vec::new();
        for _ in 0..20 {
            if reads_with_primers {
                seqs.push(format!("{P_F}{ins_short}{}", primer_pair.rc_rev));
            } else {
                seqs.push(ins_short.clone());
            }
        }
        for _ in 0..15 {
            if reads_with_primers {
                seqs.push(format!("{P_F}{ins_long}{}", primer_pair.rc_rev));
            } else {
                seqs.push(ins_long.clone());
            }
        }
        seqs
    }

    #[test]
    fn catalog_measurement_modes_produce_compatible_outputs() {
        let pair = primer_pair();
        let seqs = synthetic_inserts(&pair, true);
        for mode in [
            CatalogMeasureMode::Tract,
            CatalogMeasureMode::Cigar,
            CatalogMeasureMode::CigarNorm,
            CatalogMeasureMode::AlleleTemplateTract,
        ] {
            let cfg = CatalogConfig {
                measure_mode: mode,
                ..CatalogConfig::default()
            };
            let res = discover_prod_catalog_v1(&seqs, "bc", "P1", Some(&pair), &cfg, false);
            assert_eq!(res.diag.primer_mode, "trimmed", "mode={mode:?}");
            assert_eq!(res.diag.n_trimmed, 35, "mode={mode:?}");
            assert_eq!(res.diag.n_reads_raw, 35);
            assert!(!res.measurement.regions.is_empty(), "mode={mode:?}");
            let total: u64 = res
                .measurement
                .regions
                .iter()
                .map(|r| r.counts_adj.values().sum::<u64>())
                .sum();
            assert!(total > 0 && total <= 35, "mode={mode:?} total={total}");
            // At least one SSR locus should separate the two alleles.
            let mut saw_short = false;
            let mut saw_long = false;
            for r in &res.measurement.regions {
                if r.counts_adj.contains_key(&12) {
                    saw_short = true;
                }
                if r.counts_adj.contains_key(&16) {
                    saw_long = true;
                }
            }
            assert!(
                saw_short || saw_long,
                "mode={mode:?} counts={:?}",
                res.measurement.regions.iter().map(|r| &r.counts_adj).collect::<Vec<_>>()
            );
            assert!(!res.flanks.is_empty(), "mode={mode:?}");
            for row in &res.flanks {
                assert_eq!(row.fields().len(), 37);
                assert!(!row.left_flank.is_empty());
                assert!(!row.right_flank.is_empty());
            }
        }
    }

    #[test]
    fn auto_primer_mode_falls_back_to_insert_only() {
        let pair = primer_pair();
        let seqs = synthetic_inserts(&pair, false);
        let cfg = CatalogConfig::default();
        let res = discover_prod_catalog_v1(&seqs, "bc", "P1", Some(&pair), &cfg, false);
        assert_eq!(res.diag.primer_mode, "insert_only");
        assert_eq!(res.diag.n_trimmed, 0);
        assert!(!res.measurement.regions.is_empty());
    }

    #[test]
    fn catalog_diagnostics_json_is_valid_and_flank_compatible() {
        let pair = primer_pair();
        let seqs = synthetic_inserts(&pair, true);
        let cfg = CatalogConfig::default();
        let mut res = discover_prod_catalog_v1(&seqs, "bc", "P1", Some(&pair), &cfg, false);
        res.diag.gate = "hybrid".to_string();
        res.diag.chosen = "catalog".to_string();
        res.diag.gate_reason = "boundary_allele_specific".to_string();
        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join("cat.jsonl");
        write_catalog_diagnostics(&path, &[res.diag]).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let v: serde_json::Value = serde_json::from_str(text.trim()).unwrap();
        assert_eq!(v["barcode"], "bc");
        assert_eq!(v["primer"], "P1");
        assert!(v["regions"].is_array());
        assert!(v["catalog_members"].is_array());
    }
}

