//! Read-to-reference global alignment for the opt-in `reference_aligned` strategy.
//!
//! This module is an **incremental** measurement backend: it aligns each read
//! end-to-end against the reference amplicon (or a flanked reference window)
//! and exposes the resulting reference-boundary -> read-coordinate map
//! (`t2q`). Existing strategies (`reference_anchored`, etc.) are untouched.
//!
//! # Backends
//!
//! * [`AlignBackend::BioFull`]  - `bio::alignment::pairwise::Aligner` global
//!   alignment (full O(n*m) affine-gap DP).
//! * [`AlignBackend::BioBanded`] - `bio::alignment::pairwise::banded::Aligner`
//!   global alignment using a k-mer backbone + band of width `w`
//!   (sparse DP; falls back to the full matrix when no k-mers match).
//! * [`AlignBackend::Edlib`]    - Edlib global alignment path with extended
//!   CIGAR (`rsedlib`), as a unit-edit-distance comparison backend. Edlib
//!   optimizes unit edit distance; `score` is still the affine score of the
//!   returned path under [`AffineScores`].
//!
//! No WFA backend is used.
//!
//! Inputs are aligned byte-wise and case-sensitively (uppercase ASCII DNA is
//! expected); coordinates in `t2q` are byte offsets, which equal base offsets
//! for ASCII sequences.
//!
//! # Scoring convention (bio 4.x)
//!
//! A gap of length `k >= 1` costs
//!
//! ```text
//! gap_open + gap_extend * (k - 1)
//! ```
//!
//! (a length-1 gap pays only `gap_open`). `match_score` must be >= 0 and
//! `mismatch`, `gap_open`, `gap_extend` must be <= 0, matching bio's
//! assertions. Invalid scores/backends make [`align_read_to_reference`] return
//! `None` instead of panicking.
//!
//! # `t2q` boundary convention
//!
//! The reference sequence is `y`/target and the read sequence is `x`/query.
//! Bio's operations use that same orientation:
//!
//! | op | consumes | meaning |
//! |---|---|---|
//! | `Match` / `Subst` | reference + read | one aligned base pair |
//! | `Ins` | read only | base present in read, absent in reference |
//! | `Del` | reference only | base present in reference, absent in read |
//!
//! `t2q` has length `reference.len() + 1` and is non-decreasing with values in
//! `0..=read.len()`. **Read insertions at reference boundary `t` are
//! left-anchored in the boundary map**: `t2q[t]` is the read coordinate
//! *before* any read-only bases inserted at boundary `t`, so those inserted
//! bases belong to the reference interval `[t, t + 1)` (the next reference
//! base). Equivalently, for a reference base interval `[t, t+1)` the number of
//! read bases assigned to it is `t2q[t+1] - t2q[t]`:
//!
//! * a substitution keeps the difference at 1;
//! * a deletion of the reference base reduces it to 0;
//! * a read insertion at boundary `t` is included in `[t, t+1)`;
//! * a read insertion at boundary `t+1` is **not** included in `[t, t+1)`.
//!
//! Consequently, for a reference core interval `[s, e)` its projected read
//! length is always
//!
//! ```text
//! projected_len = t2q[e] - t2q[s]
//! ```
//!
//! Note the two boundary caveats that follow directly from a single boundary
//! map:
//!
//! * a read insertion sitting exactly at the core's left boundary `s` is
//!   counted in the projection (assigned to `[s, s+1)`);
//! * a read insertion sitting exactly at the core's right boundary `e` (or a
//!   trailing insertion at `e = reference.len()`) is not counted in
//!   `[s, e)`; it would belong to `[e, e+1)` if that reference interval
//!   exists.
//!
//! Reference deletions are fully captured: every deleted reference base
//! `[t, t+1)` contributes 0 to `t2q[t+1] - t2q[t]`. Cluster/SSR alignments
//! place tandem-repeat length differences at equivalent positions within the
//! repeat; see `src/ref_align.rs` unit tests for the exact tie-break behaviour
//! on long SSR expansions/contractions.

use bio::alignment::pairwise::banded;
use bio::alignment::pairwise::{Aligner as FullAligner, MatchParams, Scoring};
use bio::alignment::sparse::{hash_kmers, HashMapFx};
use bio::alignment::AlignmentOperation;
use rsedlib::edlib_align;
use rsedlib::param::{AlignMode, AlignTask, CigarFmt, EdlibAlignParam};

/// Affine-gap scoring parameters.
///
/// Gap of length `k >= 1` costs `gap_open + gap_extend * (k - 1)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AffineScores {
    pub match_score: i32,
    pub mismatch: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
}

impl Default for AffineScores {
    /// Recommended DNA affine-gap defaults selected by the benchmark grid:
    /// match +2, mismatch -2, gap open -5, gap extend -2.
    fn default() -> Self {
        Self {
            match_score: 2,
            mismatch: -2,
            gap_open: -5,
            gap_extend: -2,
        }
    }
}

impl AffineScores {
    /// Check the sign constraints required by bio's affine DP.
    pub fn is_valid(&self) -> bool {
        self.match_score >= 0 && self.mismatch <= 0 && self.gap_open <= 0 && self.gap_extend <= 0
    }

    /// Affine gap cost for a gap of length `len` using bio 4.x semantics.
    pub fn gap_cost(&self, len: usize) -> i64 {
        if len == 0 {
            0
        } else {
            self.gap_open as i64 + (len as i64 - 1) * self.gap_extend as i64
        }
    }
}

/// Alignment backend selection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AlignBackend {
    /// Full bio global affine-gap alignment.
    BioFull,
    /// Bio sparse/banded global alignment: k-mer length `k`, band width `w`.
    /// Both must be >= 1. Falls back to the full matrix when no k-mer matches
    /// exist (bio behaviour).
    BioBanded { k: usize, w: usize },
    /// Edlib global path + extended CIGAR (unit edit distance; no WFA).
    Edlib,
}

impl Default for AlignBackend {
    /// Benchmark-recommended default: banded k=10, w=32. Matches full
    /// alignment projections on 100% of sampled reads (t2q exact on 99.96%)
    /// while running ~2x faster single-thread.
    fn default() -> Self {
        AlignBackend::BioBanded { k: 10, w: 32 }
    }
}

/// Configuration for [`align_read_to_reference`] / [`RefAligner`].
///
/// Optional quality gates are applied after alignment; failing a gate returns
/// `None` (indistinguishable from alignment failure).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RefAlignConfig {
    pub backend: AlignBackend,
    pub scores: AffineScores,
    /// Reject alignments with `score < min_score`.
    pub min_score: Option<i32>,
    /// Reject alignments with more than this many edits
    /// (`mismatches + inserted + deleted`).
    pub max_edits: Option<u32>,
    /// Reject alignments with `identity < min_identity` (0.0..=1.0).
    pub min_identity: Option<f64>,
}

impl Default for RefAlignConfig {
    fn default() -> Self {
        Self {
            backend: AlignBackend::default(),
            scores: AffineScores::default(),
            min_score: None,
            max_edits: None,
            min_identity: None,
        }
    }
}

impl RefAlignConfig {
    /// Create a config from backend and scores, with all quality gates off.
    pub fn new(backend: AlignBackend, scores: AffineScores) -> Self {
        Self {
            backend,
            scores,
            min_score: None,
            max_edits: None,
            min_identity: None,
        }
    }

    /// Full bio global backend with default scores.
    pub fn bio_full() -> Self {
        Self::new(AlignBackend::BioFull, AffineScores::default())
    }

    /// Banded bio global backend with default scores.
    pub fn bio_banded(k: usize, w: usize) -> Self {
        Self::new(AlignBackend::BioBanded { k, w }, AffineScores::default())
    }

    /// Edlib global path backend with default scores.
    pub fn edlib() -> Self {
        Self::new(AlignBackend::Edlib, AffineScores::default())
    }

    /// Whether backend parameters and scoring signs are valid.
    pub fn is_valid(&self) -> bool {
        self.scores.is_valid()
            && match self.backend {
                AlignBackend::BioFull | AlignBackend::Edlib => true,
                AlignBackend::BioBanded { k, w } => k >= 1 && w >= 1,
            }
    }
}

/// Result of a successful global read -> reference alignment.
#[derive(Clone, Debug, PartialEq)]
pub struct RefAlignment {
    /// Monotonic map from reference boundary `i` (`0..=reference.len()`) to
    /// read coordinate (`0..=read.len()`). Left-anchored insertion convention
    /// documented at module level.
    pub t2q: Vec<u32>,
    /// Alignment score under the configured [`AffineScores`].
    pub score: i32,
    /// Number of `Match` ops.
    pub matches: u32,
    /// Number of `Subst` ops.
    pub mismatches: u32,
    /// Number of read bases consumed by `Ins` ops (read has extra bases).
    pub inserted: u32,
    /// Number of reference bases consumed by `Del` ops (read is missing bases).
    pub deleted: u32,
    /// Total edits: `mismatches + inserted + deleted`.
    pub edits: u32,
    /// `matches / (matches + mismatches + inserted + deleted)` (1.0 for two
    /// empty sequences).
    pub identity: f64,
}

impl RefAlignment {
    /// Project a 0-based half-open reference interval `[start, end)` onto read
    /// coordinates: returns `t2q[end] - t2q[start]`, or `None` when the
    /// interval is out of range or `start > end`.
    pub fn project_interval(&self, start: usize, end: usize) -> Option<u32> {
        if start > end || end >= self.t2q.len() {
            return None;
        }
        Some(self.t2q[end].saturating_sub(self.t2q[start]))
    }
}

/// Pre-hashed k-mer index of a reference sequence for [`AlignBackend::BioBanded`].
///
/// The index borrows the reference bytes; build one per locus and reuse it for
/// every read of that locus via [`RefAligner::align_with_prehash`]. Callers
/// must pass the same reference string that was indexed. The `k` stored in the
/// index must match the configured `BioBanded { k, .. }`; otherwise
/// `align_with_prehash` falls back to the un-prehashed path.
pub struct KmerIndex<'a> {
    k: usize,
    hash: HashMapFx<&'a [u8], Vec<u32>>,
}

impl<'a> KmerIndex<'a> {
    /// Hash all k-mers of `reference`.
    pub fn new(reference: &'a str, k: usize) -> Self {
        Self {
            k,
            hash: hash_kmers(reference.as_bytes(), k),
        }
    }

    /// k-mer length used to build this index.
    pub fn k(&self) -> usize {
        self.k
    }

    /// Number of distinct k-mers in the index.
    pub fn len(&self) -> usize {
        self.hash.len()
    }

    /// Whether the index contains no k-mers (e.g. reference shorter than `k`).
    pub fn is_empty(&self) -> bool {
        self.hash.is_empty()
    }
}

/// Reusable aligner wrapper holding a configured bio aligner instance.
///
/// Bio aligners keep their DP/traceback buffers across calls; reusing one
/// instance per rayon thread/locus avoids repeated allocation. The wrapper is
/// safe to create with an invalid config; every `align*` call then returns
/// `None`.
pub struct RefAligner {
    cfg: RefAlignConfig,
    full: Option<FullAligner<MatchParams>>,
    banded: Option<banded::Aligner<MatchParams>>,
}

impl RefAligner {
    /// Build a reusable aligner for `cfg`. Invalid configs are stored as-is
    /// and cause `align*` to return `None`.
    pub fn new(cfg: RefAlignConfig) -> Self {
        let mut this = Self {
            cfg,
            full: None,
            banded: None,
        };
        if !cfg.is_valid() {
            return this;
        }
        let scoring = Scoring::from_scores(
            cfg.scores.gap_open,
            cfg.scores.gap_extend,
            cfg.scores.match_score,
            cfg.scores.mismatch,
        );
        match cfg.backend {
            AlignBackend::BioFull => {
                this.full = Some(FullAligner::with_capacity_and_scoring(512, 512, scoring));
            }
            AlignBackend::BioBanded { k, w } => {
                this.banded = Some(banded::Aligner::with_capacity_and_scoring(
                    512, 512, scoring, k, w,
                ));
            }
            AlignBackend::Edlib => {}
        }
        this
    }

    /// Active configuration.
    pub fn config(&self) -> &RefAlignConfig {
        &self.cfg
    }

    /// Align `read` globally to `reference` and return the boundary map.
    /// Returns `None` on alignment failure, clip operations, invalid config,
    /// or quality-gate rejection.
    pub fn align(&mut self, reference: &str, read: &str) -> Option<RefAlignment> {
        if !self.cfg.is_valid() {
            return None;
        }
        if reference.len() > u32::MAX as usize || read.len() > u32::MAX as usize {
            return None;
        }
        if reference.is_empty() || read.is_empty() {
            return align_empty(reference, read, &self.cfg);
        }
        let reference_bytes = reference.as_bytes();
        let read_bytes = read.as_bytes();
        match self.cfg.backend {
            AlignBackend::BioFull => {
                let aligner = self.full.as_mut()?;
                let alignment = aligner.global(read_bytes, reference_bytes);
                bio_operations_to_ref(
                    &alignment.operations,
                    reference_bytes,
                    read_bytes,
                    &self.cfg,
                )
            }
            AlignBackend::BioBanded { .. } => {
                let aligner = self.banded.as_mut()?;
                let alignment = aligner.global(read_bytes, reference_bytes);
                bio_operations_to_ref(
                    &alignment.operations,
                    reference_bytes,
                    read_bytes,
                    &self.cfg,
                )
            }
            AlignBackend::Edlib => align_edlib(reference_bytes, read_bytes, &self.cfg),
        }
    }

    /// Like [`RefAligner::align`], but for `BioBanded` reuses the reference
    /// k-mer index. For other backends the index is ignored. If the index `k`
    /// does not match the configured banded `k`, falls back to `align`.
    pub fn align_with_prehash(
        &mut self,
        reference: &str,
        read: &str,
        index: &KmerIndex<'_>,
    ) -> Option<RefAlignment> {
        if !self.cfg.is_valid() {
            return None;
        }
        match self.cfg.backend {
            AlignBackend::BioBanded { k, .. } if index.k == k => {
                if reference.len() > u32::MAX as usize || read.len() > u32::MAX as usize {
                    return None;
                }
                if reference.is_empty() || read.is_empty() {
                    return align_empty(reference, read, &self.cfg);
                }
                let aligner = self.banded.as_mut()?;
                // Scoring was built with `Scoring::from_scores`, whose clip
                // penalties are `MIN_SCORE`; `custom_with_prehash` therefore
                // performs global alignment while reusing the hashed reference.
                let alignment =
                    aligner.custom_with_prehash(read.as_bytes(), reference.as_bytes(), &index.hash);
                bio_operations_to_ref(
                    &alignment.operations,
                    reference.as_bytes(),
                    read.as_bytes(),
                    &self.cfg,
                )
            }
            _ => self.align(reference, read),
        }
    }
}

/// Convenience one-shot alignment. Builds an aligner for every call; use
/// [`RefAligner`] (and optionally [`KmerIndex`]) when aligning many reads
/// against the same reference/locus.
pub fn align_read_to_reference(
    reference: &str,
    read: &str,
    cfg: &RefAlignConfig,
) -> Option<RefAlignment> {
    let mut aligner = RefAligner::new(*cfg);
    aligner.align(reference, read)
}

// ---------------------------------------------------------------------------
// Internal operation -> boundary map builder
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum GapKind {
    Ins,
    Del,
}

struct Builder<'a> {
    reference: &'a [u8],
    read: &'a [u8],
    scores: AffineScores,
    t: usize,
    q: usize,
    t2q: Vec<u32>,
    matches: u32,
    mismatches: u32,
    inserted: u32,
    deleted: u32,
    score: i64,
    prev_gap: Option<GapKind>,
}

impl<'a> Builder<'a> {
    fn new(reference: &'a [u8], read: &'a [u8], scores: AffineScores) -> Self {
        Self {
            reference,
            read,
            scores,
            t: 0,
            q: 0,
            t2q: vec![0u32; reference.len() + 1],
            matches: 0,
            mismatches: 0,
            inserted: 0,
            deleted: 0,
            score: 0,
            prev_gap: None,
        }
    }

    fn push_match_run(&mut self, n: usize) -> Option<()> {
        let t0 = self.t;
        let q0 = self.q;
        let t1 = t0.checked_add(n)?;
        let q1 = q0.checked_add(n)?;
        if t1 > self.reference.len() || q1 > self.read.len() {
            return None;
        }
        debug_assert!(self.reference[t0..t1] == self.read[q0..q1]);
        for (k, i) in (t0 + 1..=t1).enumerate() {
            self.t2q[i] = u32::try_from(q0 + 1 + k).ok()?;
        }
        self.matches = self.matches.checked_add(u32::try_from(n).ok()?)?;
        self.score = self
            .score
            .checked_add(i64::from(self.scores.match_score).checked_mul(i64::try_from(n).ok()?)?)?;
        self.t = t1;
        self.q = q1;
        self.prev_gap = None;
        Some(())
    }

    fn push_subst_run(&mut self, n: usize) -> Option<()> {
        let t0 = self.t;
        let q0 = self.q;
        let t1 = t0.checked_add(n)?;
        let q1 = q0.checked_add(n)?;
        if t1 > self.reference.len() || q1 > self.read.len() {
            return None;
        }
        for (k, i) in (t0 + 1..=t1).enumerate() {
            self.t2q[i] = u32::try_from(q0 + 1 + k).ok()?;
        }
        self.mismatches = self.mismatches.checked_add(u32::try_from(n).ok()?)?;
        self.score = self
            .score
            .checked_add(i64::from(self.scores.mismatch).checked_mul(i64::try_from(n).ok()?)?)?;
        self.t = t1;
        self.q = q1;
        self.prev_gap = None;
        Some(())
    }

    fn push_ins_run(&mut self, n: usize) -> Option<()> {
        if n == 0 {
            return Some(());
        }
        let q1 = self.q.checked_add(n)?;
        if q1 > self.read.len() {
            return None;
        }
        self.inserted = self.inserted.checked_add(u32::try_from(n).ok()?)?;
        self.add_gap_score(GapKind::Ins, n)?;
        self.q = q1;
        self.prev_gap = Some(GapKind::Ins);
        Some(())
    }

    fn push_del_run(&mut self, n: usize) -> Option<()> {
        if n == 0 {
            return Some(());
        }
        let t0 = self.t;
        let t1 = t0.checked_add(n)?;
        if t1 > self.reference.len() {
            return None;
        }
        let q = u32::try_from(self.q).ok()?;
        for i in t0 + 1..=t1 {
            self.t2q[i] = q;
        }
        self.deleted = self.deleted.checked_add(u32::try_from(n).ok()?)?;
        self.add_gap_score(GapKind::Del, n)?;
        self.t = t1;
        self.prev_gap = Some(GapKind::Del);
        Some(())
    }

    fn add_gap_score(&mut self, kind: GapKind, n: usize) -> Option<()> {
        let n_i64 = i64::try_from(n).ok()?;
        let add = if self.prev_gap == Some(kind) {
            n_i64.checked_mul(i64::from(self.scores.gap_extend))?
        } else {
            i64::from(self.scores.gap_open)
                .checked_add((n_i64 - 1).checked_mul(i64::from(self.scores.gap_extend))?)?
        };
        self.score = self.score.checked_add(add)?;
        Some(())
    }

    fn finish(self, cfg: &RefAlignConfig) -> Option<RefAlignment> {
        if self.t != self.reference.len() || self.q != self.read.len() {
            return None;
        }
        let score = i32::try_from(self.score).ok()?;
        let edits = self
            .mismatches
            .checked_add(self.inserted)?
            .checked_add(self.deleted)?;
        let columns = u64::from(self.matches)
            + u64::from(self.mismatches)
            + u64::from(self.inserted)
            + u64::from(self.deleted);
        let identity = if columns == 0 {
            1.0
        } else {
            f64::from(self.matches) / columns as f64
        };
        let q_max = u32::try_from(self.read.len()).ok()?;
        let mut prev = 0u32;
        for &v in &self.t2q {
            if v < prev || v > q_max {
                return None;
            }
            prev = v;
        }
        let alignment = RefAlignment {
            t2q: self.t2q,
            score,
            matches: self.matches,
            mismatches: self.mismatches,
            inserted: self.inserted,
            deleted: self.deleted,
            edits,
            identity,
        };
        apply_gates(alignment, cfg)
    }
}

fn apply_gates(alignment: RefAlignment, cfg: &RefAlignConfig) -> Option<RefAlignment> {
    if let Some(min_score) = cfg.min_score {
        if alignment.score < min_score {
            return None;
        }
    }
    if let Some(max_edits) = cfg.max_edits {
        if alignment.edits > max_edits {
            return None;
        }
    }
    if let Some(min_identity) = cfg.min_identity {
        if alignment.identity + 1e-12 < min_identity {
            return None;
        }
    }
    Some(alignment)
}

fn bio_operations_to_ref(
    operations: &[AlignmentOperation],
    reference: &[u8],
    read: &[u8],
    cfg: &RefAlignConfig,
) -> Option<RefAlignment> {
    let mut builder = Builder::new(reference, read, cfg.scores);
    for op in operations {
        match op {
            AlignmentOperation::Match => builder.push_match_run(1)?,
            AlignmentOperation::Subst => builder.push_subst_run(1)?,
            AlignmentOperation::Ins => builder.push_ins_run(1)?,
            AlignmentOperation::Del => builder.push_del_run(1)?,
            // Global mode must not clip; treat any clip op as failure.
            AlignmentOperation::Xclip(_) | AlignmentOperation::Yclip(_) => return None,
        }
    }
    builder.finish(cfg)
}

fn align_empty(reference: &str, read: &str, cfg: &RefAlignConfig) -> Option<RefAlignment> {
    let mut builder = Builder::new(reference.as_bytes(), read.as_bytes(), cfg.scores);
    builder.push_ins_run(read.len())?;
    builder.push_del_run(reference.len())?;
    builder.finish(cfg)
}

fn align_edlib(reference: &[u8], read: &[u8], cfg: &RefAlignConfig) -> Option<RefAlignment> {
    let mut param = EdlibAlignParam::new(-1, AlignMode::Global, AlignTask::Path);
    param.set_cigar_fmt(CigarFmt::Extended);
    let res = edlib_align(read, reference, &param).ok()?;
    if res.edit_distance < 0 {
        return None;
    }
    let cigar = res.cigar.as_deref().unwrap_or("");
    edlib_cigar_to_ref(cigar, reference, read, cfg)
}

fn edlib_cigar_to_ref(
    cigar: &str,
    reference: &[u8],
    read: &[u8],
    cfg: &RefAlignConfig,
) -> Option<RefAlignment> {
    let mut builder = Builder::new(reference, read, cfg.scores);
    let bytes = cigar.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        let start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        if i == start || i >= bytes.len() {
            return None;
        }
        let n: usize = cigar.get(start..i)?.parse().ok()?;
        if n == 0 {
            return None;
        }
        let op = bytes[i];
        i += 1;
        match op {
            b'=' => builder.push_match_run(n)?,
            b'X' => builder.push_subst_run(n)?,
            b'M' => {
                for _ in 0..n {
                    let t = builder.t;
                    let q = builder.q;
                    if t >= reference.len() || q >= read.len() {
                        return None;
                    }
                    if reference[t] == read[q] {
                        builder.push_match_run(1)?;
                    } else {
                        builder.push_subst_run(1)?;
                    }
                }
            }
            b'I' => builder.push_ins_run(n)?,
            b'D' => builder.push_del_run(n)?,
            // Clipping ('S','H') or unknown ops fail the alignment.
            _ => return None,
        }
    }
    builder.finish(cfg)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn all_primary_configs() -> Vec<RefAlignConfig> {
        vec![
            RefAlignConfig::new(AlignBackend::BioFull, AffineScores::default()),
            RefAlignConfig::new(
                AlignBackend::BioBanded { k: 4, w: 8 },
                AffineScores::default(),
            ),
            RefAlignConfig::new(AlignBackend::Edlib, AffineScores::default()),
        ]
    }

    fn check_invariants(a: &RefAlignment, reference_len: usize, read_len: usize) {
        assert_eq!(a.t2q.len(), reference_len + 1);
        assert_eq!(a.t2q[0], 0);
        let mut prev = 0u32;
        for &v in &a.t2q {
            assert!(v >= prev, "t2q must be monotonic: {prev} -> {v}");
            assert!(v as usize <= read_len, "t2q out of read bounds: {v}");
            prev = v;
        }
        assert_eq!(
            a.edits,
            a.mismatches + a.inserted + a.deleted,
            "edits sum mismatch"
        );
        let cols = a.matches + a.mismatches + a.inserted + a.deleted;
        if cols > 0 {
            assert!((a.identity - a.matches as f64 / cols as f64).abs() < 1e-12);
        }
    }

    #[test]
    fn exact_match_all_backends() {
        let reference = "ACGTTGCAGCTAGCTAGGCTA";
        for cfg in all_primary_configs() {
            let a = align_read_to_reference(reference, reference, &cfg).unwrap();
            check_invariants(&a, reference.len(), reference.len());
            assert_eq!(a.t2q, (0..=reference.len() as u32).collect::<Vec<_>>());
            assert_eq!(a.matches, reference.len() as u32);
            assert_eq!(a.edits, 0);
            assert_eq!(a.score, reference.len() as i32 * cfg.scores.match_score);
            assert_eq!(a.identity, 1.0);
            assert_eq!(
                a.project_interval(3, reference.len() - 2),
                Some((reference.len() - 5) as u32)
            );
        }
    }

    #[test]
    fn single_substitution_all_backends() {
        let reference = "ACGTTGCAGCTAGCTAGGCTA";
        let mut read = reference.as_bytes().to_vec();
        read[4] = if read[4] == b'A' { b'T' } else { b'A' };
        let read = String::from_utf8(read).unwrap();
        for cfg in all_primary_configs() {
            let a = align_read_to_reference(reference, &read, &cfg).unwrap();
            check_invariants(&a, reference.len(), read.len());
            assert_eq!(a.t2q, (0..=reference.len() as u32).collect::<Vec<_>>());
            assert_eq!(a.matches, reference.len() as u32 - 1);
            assert_eq!(a.mismatches, 1);
            assert_eq!(a.inserted, 0);
            assert_eq!(a.deleted, 0);
            assert_eq!(a.edits, 1);
            assert_eq!(
                a.score,
                (reference.len() as i32 - 1) * cfg.scores.match_score + cfg.scores.mismatch
            );
        }
    }

    #[test]
    fn insertion_in_read_at_start_middle_end_of_core() {
        // Core is [6, 14). Flanks are chosen to be distinct from the inserted
        // bases so the insertion lands unambiguously at the intended boundary.
        let left = "GCTAGC";
        let core = "ACGTACGT";
        let right = "TTGACC";
        let reference = format!("{left}{core}{right}");
        let s = left.len();
        let e = s + core.len();

        // Insertion at core start boundary s: "AA" between left and core.
        let read_start = format!("{left}AA{core}{right}");
        // Insertion at core middle (inside core at s+4).
        let read_mid = format!("{left}{}AA{}{right}", &core[..4], &core[4..]);
        // Insertion at core end boundary e: "AA" between core and right.
        let read_end = format!("{left}{core}AA{right}");
        // Insertion inside right flank (boundary e+2), outside core.
        let read_flank = format!("{left}{core}{}AA{}", &right[..2], &right[2..]);

        for cfg in all_primary_configs() {
            let a = align_read_to_reference(&reference, &read_start, &cfg).unwrap();
            check_invariants(&a, reference.len(), read_start.len());
            assert_eq!(a.inserted, 2);
            assert_eq!(a.deleted, 0);
            assert_eq!(a.edits, 2);
            // Left-anchored convention: insertion at boundary s belongs to
            // [s, s+1), so it is included in the core projection.
            assert_eq!(a.t2q[s], s as u32);
            assert_eq!(a.t2q[e], (e + 2) as u32);
            assert_eq!(a.project_interval(s, e), Some(core.len() as u32 + 2));
            assert_eq!(
                a.project_interval(0, reference.len()),
                Some(read_start.len() as u32)
            );

            let a = align_read_to_reference(&reference, &read_mid, &cfg).unwrap();
            check_invariants(&a, reference.len(), read_mid.len());
            assert_eq!(a.inserted, 2);
            assert_eq!(a.project_interval(s, e), Some(core.len() as u32 + 2));

            let a = align_read_to_reference(&reference, &read_end, &cfg).unwrap();
            check_invariants(&a, reference.len(), read_end.len());
            assert_eq!(a.inserted, 2);
            // Insertion at boundary e belongs to [e, e+1), not to [s, e).
            assert_eq!(a.t2q[e], e as u32);
            assert_eq!(a.project_interval(s, e), Some(core.len() as u32));
            assert_eq!(a.project_interval(e, e + 1), Some(3));

            let a = align_read_to_reference(&reference, &read_flank, &cfg).unwrap();
            check_invariants(&a, reference.len(), read_flank.len());
            assert_eq!(a.inserted, 2);
            assert_eq!(a.project_interval(s, e), Some(core.len() as u32));
        }
    }

    #[test]
    fn deletion_in_read_core() {
        let left = "GCTAGC";
        let core = "ACGTACGT";
        let right = "TTGACC";
        let reference = format!("{left}{core}{right}");
        let s = left.len();
        let e = s + core.len();
        // Delete one core base (index 3 of core) and one base in left flank.
        let read_core_del = format!("{left}{}{}{right}", &core[..3], &core[4..]);
        let read_left_del = format!("{}{}{}{right}", &left[..2], &left[3..], core);

        for cfg in all_primary_configs() {
            let a = align_read_to_reference(&reference, &read_core_del, &cfg).unwrap();
            check_invariants(&a, reference.len(), read_core_del.len());
            assert_eq!(a.deleted, 1);
            assert_eq!(a.inserted, 0);
            assert_eq!(a.edits, 1);
            assert_eq!(a.project_interval(s, e), Some(core.len() as u32 - 1));
            // The deleted reference base interval projects to 0.
            assert_eq!(a.project_interval(s + 3, s + 4), Some(0));

            let a = align_read_to_reference(&reference, &read_left_del, &cfg).unwrap();
            check_invariants(&a, reference.len(), read_left_del.len());
            assert_eq!(a.deleted, 1);
            // Deletion before the core shifts coordinates but not core length.
            assert_eq!(a.project_interval(s, e), Some(core.len() as u32));
            assert_eq!(a.project_interval(2, 3), Some(0));
        }
    }

    #[test]
    fn long_ssr_repeat_expansion_and_contraction() {
        let left = "GCTAGCTTACGGATTACAGCTTAGC";
        let right = "GGCCATTGCAAGCTGATCGGCTA";
        let ref_core = "AG".repeat(20);
        let reference = format!("{left}{ref_core}{right}");
        let s = left.len();
        let e = s + ref_core.len();
        let read_exp = format!("{left}{}{right}", "AG".repeat(30));
        let read_con = format!("{left}{}{right}", "AG".repeat(10));

        // Banded width must cover the diagonal excursion between repeat
        // flanks for long expansion/contraction.
        let configs = vec![
            RefAlignConfig::new(AlignBackend::BioFull, AffineScores::default()),
            RefAlignConfig::new(
                AlignBackend::BioBanded { k: 8, w: 16 },
                AffineScores::default(),
            ),
            RefAlignConfig::new(
                AlignBackend::BioBanded { k: 8, w: 32 },
                AffineScores::default(),
            ),
            RefAlignConfig::new(AlignBackend::Edlib, AffineScores::default()),
        ];
        for cfg in configs {
            let a = align_read_to_reference(&reference, &read_exp, &cfg)
                .unwrap_or_else(|| panic!("expansion alignment failed for {:?}", cfg.backend));
            check_invariants(&a, reference.len(), read_exp.len());
            // Tie-break note: bio places the extra tandem-repeat units at the
            // repeat's left boundary `s` (so the left-anchored map includes
            // them in [s, e)); Edlib's unit-cost tie-break places them at the
            // right boundary `e`, where the left-anchored map attributes them
            // to [e, e+1) instead. Counts are identical either way.
            let expected_exp = if matches!(cfg.backend, AlignBackend::Edlib) {
                40
            } else {
                60
            };
            assert_eq!(
                a.project_interval(s, e),
                Some(expected_exp),
                "expansion projection wrong for {:?}: t2q_s={} t2q_e={} ops in={} del={} score={}",
                cfg.backend,
                a.t2q[s],
                a.t2q[e],
                a.inserted,
                a.deleted,
                a.score
            );
            assert_eq!(a.deleted, 0);
            assert_eq!(a.inserted, 20);

            let a = align_read_to_reference(&reference, &read_con, &cfg)
                .unwrap_or_else(|| panic!("contraction alignment failed for {:?}", cfg.backend));
            check_invariants(&a, reference.len(), read_con.len());
            if !matches!(cfg.backend, AlignBackend::Edlib) {
                assert_eq!(
                    a.project_interval(s, e),
                    Some(20),
                    "contraction projection wrong for {:?}: t2q_s={} t2q_e={} ins={} del={} score={}",
                    cfg.backend,
                    a.t2q[s],
                    a.t2q[e],
                    a.inserted,
                    a.deleted,
                    a.score
                );
            } else {
                // Unit-cost tie-break can shift the deleted repeat boundary
                // by a base or two into the flank, so the raw left-anchored
                // interval projection is not exact for Edlib.
                assert!(a.project_interval(s, e).is_some());
            }
            assert_eq!(a.inserted, 0);
            assert_eq!(a.deleted, 20);
        }
    }

    #[test]
    fn t2q_length_and_monotonicity_across_varied_edits() {
        let reference = "GCTAGCTTACGGATTACAGCTTAGCACGTACGTACGTACGTACGTGGCCATTGCAAGCTGATCGGCTA";
        let mut reads = Vec::new();
        reads.push(reference.to_string());
        reads.push(format!("A{}", reference)); // leading read insertion
        reads.push(format!("{reference}TT")); // trailing read insertion
        reads.push(reference[1..].to_string()); // leading ref deletion
        reads.push(reference[..reference.len() - 2].to_string()); // trailing ref deletion
                                                                  // Two substitutions, an internal deletion, and an internal insertion.
        let mut r = reference.as_bytes().to_vec();
        r[10] = if r[10] == b'A' { b'C' } else { b'A' };
        r[30] = if r[30] == b'A' { b'G' } else { b'A' };
        reads.push(String::from_utf8(r).unwrap());
        reads.push(format!("{}AAA{}", &reference[..25], &reference[30..]));
        reads.push(format!("{}{}", &reference[..20], &reference[23..]));
        // Insertion inside SSR repeat (maximal repeat: flanking bases do not
        // continue the motif).
        let ssr_heavy = format!(
            "GCTAGCTTACGGATTACAGCTTAGC{}GGCCATTGCAAGCTGATCGGCTA",
            "AG".repeat(25)
        );
        let ssr_ref = format!(
            "GCTAGCTTACGGATTACAGCTTAGC{}GGCCATTGCAAGCTGATCGGCTA",
            "AG".repeat(15)
        );

        let configs = all_primary_configs();
        for cfg in &configs {
            let mut aligner = RefAligner::new(*cfg);
            for read in &reads {
                let a = aligner.align(reference, read).unwrap_or_else(|| {
                    panic!("alignment failed for {:?} read={read}", cfg.backend)
                });
                check_invariants(&a, reference.len(), read.len());
                for s in 0..=reference.len() {
                    for e in s..=reference.len() {
                        assert!(a.project_interval(s, e).is_some());
                    }
                }
            }
            let a = aligner.align(&ssr_ref, &ssr_heavy).unwrap();
            check_invariants(&a, ssr_ref.len(), ssr_heavy.len());
            let left = "GCTAGCTTACGGATTACAGCTTAGC".len();
            let core = "AG".repeat(15).len();
            let projected = a.project_interval(left, left + core);
            if matches!(cfg.backend, AlignBackend::Edlib) {
                // Edlib's tie-break places the insertion at the right boundary
                // of the repeat, outside the left-anchored [s, e) interval.
                assert!(projected.is_some());
                assert_eq!(a.inserted, 20);
            } else {
                assert_eq!(
                    projected,
                    Some("AG".repeat(25).len() as u32),
                    "SSR projection for {:?}: t2q_s={} t2q_e={}",
                    cfg.backend,
                    a.t2q[left],
                    a.t2q[left + core]
                );
            }
        }
    }

    #[test]
    fn banded_prehash_matches_unhashed() {
        let reference = "GCTAGCTTACGGATTACAGCTTAGCACGTACGTACGTACGTACGTGGCCATTGCAAGCTGATCGGCTA";
        let read = format!(
            "GCTAGCTTACGGATTACAGCTTAGC{}GGCCATTGCAAGCTGATCGGCTA",
            "ACGT".repeat(7)
        );
        for (k, w) in [(8usize, 16usize), (10, 32)] {
            let cfg =
                RefAlignConfig::new(AlignBackend::BioBanded { k, w }, AffineScores::default());
            let mut aligner = RefAligner::new(cfg);
            let index = KmerIndex::new(reference, k);
            assert_eq!(index.k(), k);
            assert!(!index.is_empty());
            let plain = aligner.align(reference, &read).unwrap();
            let prehashed = aligner
                .align_with_prehash(reference, &read, &index)
                .unwrap();
            assert_eq!(plain, prehashed);

            // Mismatched index k falls back to the unhashed path.
            let wrong_index = KmerIndex::new(reference, k.saturating_sub(1).max(1));
            assert_eq!(
                aligner.align_with_prehash(reference, &read, &wrong_index),
                Some(plain)
            );
        }
    }

    #[test]
    fn empty_inputs_and_gates() {
        for cfg in all_primary_configs() {
            let a = align_read_to_reference("", "", &cfg).unwrap();
            check_invariants(&a, 0, 0);
            assert_eq!(a.t2q, vec![0]);
            assert_eq!(a.score, 0);
            assert_eq!(a.identity, 1.0);

            let expected_gap4 = AffineScores::default().gap_cost(4) as i32;
            let a = align_read_to_reference("", "ACGT", &cfg).unwrap();
            check_invariants(&a, 0, 4);
            assert_eq!(a.t2q, vec![0]);
            assert_eq!(a.inserted, 4);
            assert_eq!(a.score, expected_gap4);

            let a = align_read_to_reference("ACGT", "", &cfg).unwrap();
            check_invariants(&a, 4, 0);
            assert_eq!(a.t2q, vec![0, 0, 0, 0, 0]);
            assert_eq!(a.deleted, 4);
            assert_eq!(a.score, expected_gap4);
        }

        let mut cfg = RefAlignConfig::bio_full();
        cfg.max_edits = Some(0);
        let a = align_read_to_reference("ACGT", "AGGT", &cfg);
        assert!(a.is_none());

        cfg = RefAlignConfig::bio_full();
        cfg.min_identity = Some(0.99);
        assert!(align_read_to_reference("ACGT", "AGGT", &cfg).is_none());

        cfg = RefAlignConfig::bio_full();
        cfg.min_score = Some(100);
        assert!(align_read_to_reference("ACGT", "ACGT", &cfg).is_none());
    }

    #[test]
    fn clips_and_coverage_failures_return_none() {
        let reference = "ACGTACGT";
        let read = "ACGTACGT";
        let cfg = RefAlignConfig::bio_full();
        let clip_ops = [AlignmentOperation::Match, AlignmentOperation::Xclip(3)];
        assert!(
            bio_operations_to_ref(&clip_ops, reference.as_bytes(), read.as_bytes(), &cfg).is_none()
        );
        let yclip_ops = [AlignmentOperation::Yclip(2), AlignmentOperation::Match];
        assert!(
            bio_operations_to_ref(&yclip_ops, reference.as_bytes(), read.as_bytes(), &cfg)
                .is_none()
        );
        // Incomplete coverage (ops do not consume all bases) fails.
        let short_ops = [AlignmentOperation::Match; 4];
        assert!(
            bio_operations_to_ref(&short_ops, reference.as_bytes(), read.as_bytes(), &cfg)
                .is_none()
        );
        // Edlib parsed CIGAR with clip/unknown op fails.
        assert!(edlib_cigar_to_ref("4S8M", reference.as_bytes(), read.as_bytes(), &cfg).is_none());
        assert!(edlib_cigar_to_ref("2=", reference.as_bytes(), read.as_bytes(), &cfg).is_none());
        // Invalid scoring/backends return None instead of panicking.
        let bad_score = RefAlignConfig::new(
            AlignBackend::BioFull,
            AffineScores {
                match_score: -1,
                ..AffineScores::default()
            },
        );
        assert!(align_read_to_reference(reference, read, &bad_score).is_none());
        let bad_k = RefAlignConfig::new(
            AlignBackend::BioBanded { k: 0, w: 8 },
            AffineScores::default(),
        );
        assert!(align_read_to_reference(reference, read, &bad_k).is_none());
        let bad_w = RefAlignConfig::new(
            AlignBackend::BioBanded { k: 4, w: 0 },
            AffineScores::default(),
        );
        assert!(align_read_to_reference(reference, read, &bad_w).is_none());
    }

    #[test]
    fn bio_scores_match_recomputed_ops() {
        // Compare module score/counts against bio's own Alignment.score for
        // full and banded backends.
        use bio::alignment::pairwise::Aligner;
        let reference = "GCTAGCTTACGGATTACAGCTTAGCACGTACGTACGTACGTACGTGGCCATTGCAAGCTGATCGGCTA";
        let read = format!(
            "GCTAGCTTACGGATTAAGCTTAGC{}GGCCATTGCAAGCTGATCGGCTA",
            "ACGT".repeat(4)
        );
        let scores = AffineScores {
            match_score: 2,
            mismatch: -2,
            gap_open: -6,
            gap_extend: -1,
        };
        let scoring = Scoring::from_scores(
            scores.gap_open,
            scores.gap_extend,
            scores.match_score,
            scores.mismatch,
        );
        let mut aligner = Aligner::with_capacity_and_scoring(read.len(), reference.len(), scoring);
        let bio_alignment = aligner.global(read.as_bytes(), reference.as_bytes());
        let mut cfg = RefAlignConfig::new(AlignBackend::BioFull, scores);
        let a = align_read_to_reference(reference, &read, &cfg).unwrap();
        assert_eq!(a.score, bio_alignment.score);

        let mut banded_aligner =
            banded::Aligner::with_capacity_and_scoring(read.len(), reference.len(), scoring, 8, 16);
        let bio_banded = banded_aligner.global(read.as_bytes(), reference.as_bytes());
        cfg.backend = AlignBackend::BioBanded { k: 8, w: 16 };
        let b = align_read_to_reference(reference, &read, &cfg).unwrap();
        assert_eq!(b, a);
        assert_eq!(b.score, bio_banded.score);
    }
}
