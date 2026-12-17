//! Primer-stage mismatch-cluster consensus identification and
//! paralog/off-target routing.
//!
//! This stage runs after `amplicut` and before SSR measurement when
//! `--primer-cluster-filter true` is set. It re-checks every per-locus read
//! against the target primer pair at both ends, groups reads by primer-match
//! signature, builds read-level consensus for each cluster, classifies clusters
//! with cross-sample statistics (within one run only), and writes filtered /
//! off-target / review FASTQs plus cluster tables, consensus FASTA and QC JSON.

use std::collections::HashMap;
use std::fmt;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{anyhow, bail, Context, Result};
use rayon::prelude::*;
use rsedlib::param::{AlignMode, AlignTask, CigarFmt, EdlibAlignParam};

use crate::amplicut_stage::locus_fastq;
use crate::measure::MeasureParams;
use crate::model::BarcodeFastq;
use crate::ssr;

/// Alignment identity threshold used when counting reads that support a
/// cluster consensus ("low-proportion sequencing error sites" allowed).
pub const CONSENSUS_SUPPORT_IDENTITY: f64 = 0.95;
/// Allowed fraction of non-primer, non-SSR alignment differences before
/// divergence is considered significant. At least one difference is always
/// tolerated (covers single flank SNP + primer-site variant cases).
pub const NON_SSR_DIFF_RATE_ALLOWANCE: f64 = 0.01;

const RATIO_BAND_HET_LO: f64 = 0.35;
const RATIO_BAND_HET_HI: f64 = 0.65;
const RATIO_BAND_HOM_LO: f64 = 0.75;
const SSR_BOUNDARY_MARGIN: usize = 5;
const THREE_PRIME_WINDOW: usize = 5;

/// Classification thresholds exposed on the CLI.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PrimerClusterParams {
    pub min_reads: usize,
    pub consensus_frac: f64,
    pub signature_frac: f64,
    pub paralog_identity: f64,
    pub allele_identity: f64,
    pub cross_sample_presence: f64,
    pub review_in_genotyping: bool,
}

impl Default for PrimerClusterParams {
    fn default() -> Self {
        Self {
            min_reads: 10,
            consensus_frac: 0.80,
            signature_frac: 0.80,
            paralog_identity: 0.90,
            allele_identity: 0.95,
            cross_sample_presence: 0.80,
            review_in_genotyping: false,
        }
    }
}

/// Final routing decision for a primer-match cluster.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Classification {
    /// Exact primer match (main locus template); always kept.
    Main,
    /// Low support / no robust consensus; excluded from typing.
    Noise,
    /// Paralog / off-target product; excluded from main locus typing.
    ParalogOffTarget,
    /// Candidate real primer-site allele; kept and fed to SSR measurement.
    CandidateAllele,
    /// Unresolved; excluded by default, optionally kept for SSR typing.
    Review,
}

impl Classification {
    pub fn as_str(self) -> &'static str {
        match self {
            Classification::Main => "MAIN",
            Classification::Noise => "NOISE",
            Classification::ParalogOffTarget => "PARALOG_OFF_TARGET",
            Classification::CandidateAllele => "CANDIDATE_ALLELE",
            Classification::Review => "REVIEW",
        }
    }

    fn is_kept(self, review_in_genotyping: bool) -> bool {
        match self {
            Classification::Main | Classification::CandidateAllele => true,
            Classification::Review => review_in_genotyping,
            Classification::Noise | Classification::ParalogOffTarget => false,
        }
    }
}

impl fmt::Display for Classification {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// One edit between a read end and the expected primer sequence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EditKind {
    Sub,
    Del,
    Ins,
}

impl EditKind {
    fn as_str(self) -> &'static str {
        match self {
            EditKind::Sub => "sub",
            EditKind::Del => "del",
            EditKind::Ins => "ins",
        }
    }

    fn rank(self) -> u8 {
        match self {
            EditKind::Sub => 0,
            EditKind::Del => 1,
            EditKind::Ins => 2,
        }
    }
}

/// Primer-oriented edit description (positions are 1-based for sub/del;
/// insertions store the number of primer bases before the inserted base).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PrimerEdit {
    pub pos: usize,
    pub kind: EditKind,
    pub from: Option<u8>,
    pub to: Option<u8>,
    pub three_prime: bool,
}

impl PrimerEdit {
    fn sort_key(&self) -> (usize, u8, u8, u8) {
        (
            self.pos,
            self.kind.rank(),
            self.from.unwrap_or(b'-'),
            self.to.unwrap_or(b'-'),
        )
    }

    fn fmt_token(&self) -> String {
        let base = match self.kind {
            EditKind::Sub => format!(
                "sub@{}:{}>{}",
                self.pos,
                self.from.unwrap_or(b'?') as char,
                self.to.unwrap_or(b'?') as char
            ),
            EditKind::Del => format!("del@{}:{}", self.pos, self.from.unwrap_or(b'?') as char),
            EditKind::Ins => format!("ins@{}:{}", self.pos, self.to.unwrap_or(b'?') as char),
        };
        if self.three_prime {
            format!("{base}(3p)")
        } else {
            base
        }
    }

    fn fmt_position(&self) -> String {
        let base = match self.kind {
            EditKind::Sub => format!(
                "{}:{}:{}>{}",
                self.kind.as_str(),
                self.pos,
                self.from.unwrap_or(b'?') as char,
                self.to.unwrap_or(b'?') as char
            ),
            EditKind::Del => format!(
                "{}:{}:{}",
                self.kind.as_str(),
                self.pos,
                self.from.unwrap_or(b'?') as char
            ),
            EditKind::Ins => format!(
                "{}:{}:{}",
                self.kind.as_str(),
                self.pos,
                self.to.unwrap_or(b'?') as char
            ),
        };
        if self.three_prime {
            format!("{base}(3p)")
        } else {
            base
        }
    }
}

/// Combined forward/reverse primer-match signature.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PrimerSignature {
    pub f_edits: Vec<PrimerEdit>,
    pub r_edits: Vec<PrimerEdit>,
}

impl PrimerSignature {
    pub fn exact() -> Self {
        Self {
            f_edits: Vec::new(),
            r_edits: Vec::new(),
        }
    }

    pub fn is_exact(&self) -> bool {
        self.f_edits.is_empty() && self.r_edits.is_empty()
    }

    pub fn edit_count(&self) -> usize {
        self.f_edits.len() + self.r_edits.len()
    }

    fn normalize(&mut self) {
        self.f_edits.sort_by_key(|e| e.sort_key());
        self.r_edits.sort_by_key(|e| e.sort_key());
    }

    /// Canonical human-readable signature, e.g.
    /// `F:sub@21:G>T(3p);R:exact`.
    pub fn canonical(&self) -> String {
        let fmt_end = |edits: &[PrimerEdit]| {
            if edits.is_empty() {
                "exact".to_string()
            } else {
                edits
                    .iter()
                    .map(PrimerEdit::fmt_token)
                    .collect::<Vec<_>>()
                    .join(",")
            }
        };
        format!("F:{};R:{}", fmt_end(&self.f_edits), fmt_end(&self.r_edits))
    }

    /// Position/type summary for the `edit_positions` output column.
    pub fn positions_string(&self) -> String {
        let fmt_end = |edits: &[PrimerEdit]| {
            if edits.is_empty() {
                "exact".to_string()
            } else {
                edits
                    .iter()
                    .map(PrimerEdit::fmt_position)
                    .collect::<Vec<_>>()
                    .join(",")
            }
        };
        format!("F:{};R:{}", fmt_end(&self.f_edits), fmt_end(&self.r_edits))
    }

    /// Parses a canonical signature string produced by
    /// [`PrimerSignature::canonical`].
    pub fn parse(s: &str) -> Result<Self> {
        let mut sig = Self::exact();
        let body = s.trim();
        if body.is_empty() {
            bail!("empty primer signature");
        }
        for part in body.split(';') {
            let (end, rest) = part
                .split_once(':')
                .ok_or_else(|| anyhow!("invalid signature segment '{part}'"))?;
            let edits = if rest == "exact" {
                Vec::new()
            } else {
                rest.split(',')
                    .map(parse_edit_token)
                    .collect::<Result<Vec<_>>>()?
            };
            match end {
                "F" => sig.f_edits = edits,
                "R" => sig.r_edits = edits,
                other => bail!("invalid signature end '{other}'"),
            }
        }
        sig.normalize();
        Ok(sig)
    }
}

fn parse_edit_token(tok: &str) -> Result<PrimerEdit> {
    let (core, three_prime) = match tok.strip_suffix("(3p)") {
        Some(rest) => (rest, true),
        None => (tok, false),
    };
    let (kind_s, rest) = core
        .split_once('@')
        .ok_or_else(|| anyhow!("invalid edit token '{tok}'"))?;
    let (pos_s, detail) = rest
        .split_once(':')
        .ok_or_else(|| anyhow!("invalid edit token '{tok}'"))?;
    let pos: usize = pos_s
        .parse()
        .with_context(|| format!("invalid edit position in '{tok}'"))?;
    let (kind, from, to) = match kind_s {
        "sub" => {
            let (a, b) = detail
                .split_once('>')
                .ok_or_else(|| anyhow!("invalid substitution '{tok}'"))?;
            (
                EditKind::Sub,
                Some(parse_base(a, tok)?),
                Some(parse_base(b, tok)?),
            )
        }
        "del" => (EditKind::Del, Some(parse_base(detail, tok)?), None),
        "ins" => (EditKind::Ins, None, Some(parse_base(detail, tok)?)),
        _ => bail!("invalid edit kind in '{tok}'"),
    };
    Ok(PrimerEdit {
        pos,
        kind,
        from,
        to,
        three_prime,
    })
}

fn parse_base(s: &str, tok: &str) -> Result<u8> {
    let bytes = s.as_bytes();
    if bytes.len() != 1 {
        bail!("invalid base in '{tok}'");
    }
    Ok(bytes[0].to_ascii_uppercase())
}

impl fmt::Display for PrimerSignature {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.canonical())
    }
}

fn complement_base(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    }
}

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement_base(b)).collect()
}

fn is_three_prime(pos: usize, primer_len: usize) -> bool {
    let start = primer_len.saturating_sub(THREE_PRIME_WINDOW - 1).max(1);
    pos >= start && pos <= primer_len
}

#[derive(Clone, Debug)]
struct PrimerSeqs {
    fwd: Vec<u8>,
    rc_rev: Vec<u8>,
    fwd_len: usize,
    rev_len: usize,
}

fn load_primer_seqs(path: &Path, names: &[String]) -> Result<HashMap<String, PrimerSeqs>> {
    let loaded = amplicut::load_primers(path)
        .with_context(|| format!("cannot load primer table {}", path.display()))?;
    let mut by_name = HashMap::new();
    for p in loaded {
        let fwd: Vec<u8> = p
            .forward
            .as_bytes()
            .iter()
            .map(|b| b.to_ascii_uppercase())
            .collect();
        let rev: Vec<u8> = p
            .reverse
            .as_bytes()
            .iter()
            .map(|b| b.to_ascii_uppercase())
            .collect();
        let rc_rev = reverse_complement(&rev);
        let fwd_len = fwd.len();
        let rev_len = rev.len();
        by_name.insert(
            p.name,
            PrimerSeqs {
                fwd,
                rc_rev,
                fwd_len,
                rev_len,
            },
        );
    }
    for name in names {
        if !by_name.contains_key(name) {
            bail!(
                "primer '{name}' missing from primer table {}",
                path.display()
            );
        }
    }
    Ok(by_name)
}

// ---------------------------------------------------------------------------
// Primer end alignment / signature extraction
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EditOp {
    Sub { idx: usize, to: u8 },
    Del { idx: usize },
    Ins { idx: usize, base: u8 },
}

const BT_NONE: u8 = 0;
const BT_START: u8 = 1;
const BT_MATCH: u8 = 2;
const BT_SUB: u8 = 3;
const BT_DEL: u8 = 4;
const BT_INS: u8 = 5;

/// Aligns `pattern` to the prefix of `text` (start-anchored, end-free in
/// `text`) using unit-cost Levenshtein edit distance. Returns edit operations
/// in left-to-right pattern order.
fn align_prefix_ops(pattern: &[u8], text: &[u8]) -> Vec<EditOp> {
    let m = pattern.len();
    let n = text.len();
    if m == 0 {
        return Vec::new();
    }
    let cols = n + 1;
    let mut dp = vec![u32::MAX / 4; (m + 1) * cols];
    let mut bt = vec![BT_NONE; (m + 1) * cols];

    dp[0] = 0;
    bt[0] = BT_START;
    for j in 1..=n {
        dp[j] = j as u32;
        bt[j] = BT_INS;
    }
    for i in 1..=m {
        dp[i * cols] = i as u32;
        bt[i * cols] = BT_DEL;
    }
    for i in 1..=m {
        let pi = pattern[i - 1];
        for j in 1..=n {
            let idx = i * cols + j;
            let diag = dp[(i - 1) * cols + (j - 1)];
            let (sub_cost, sub_bt) = if pi == text[j - 1] {
                (diag, BT_MATCH)
            } else {
                (diag + 1, BT_SUB)
            };
            let del = dp[(i - 1) * cols + j] + 1;
            let ins = dp[i * cols + (j - 1)] + 1;
            let mut best = sub_cost;
            let mut op = sub_bt;
            if del < best {
                best = del;
                op = BT_DEL;
            }
            if ins < best {
                best = ins;
                op = BT_INS;
            }
            dp[idx] = best;
            bt[idx] = op;
        }
    }

    let lo = if m > 3 { (m - 3).min(n) } else { 0 };
    let mut best_j = lo;
    let mut best_val = dp[m * cols + lo];
    let mut best_dist = (lo as isize - m as isize).unsigned_abs();
    for j in (lo + 1)..=n {
        let val = dp[m * cols + j];
        let dist = (j as isize - m as isize).unsigned_abs();
        if val < best_val || (val == best_val && dist < best_dist) {
            best_val = val;
            best_j = j;
            best_dist = dist;
        }
    }

    let mut i = m;
    let mut j = best_j;
    let mut ops = Vec::new();
    while i > 0 || j > 0 {
        match bt[i * cols + j] {
            BT_START => break,
            BT_MATCH => {
                i -= 1;
                j -= 1;
            }
            BT_SUB => {
                ops.push(EditOp::Sub {
                    idx: i - 1,
                    to: text[j - 1],
                });
                i -= 1;
                j -= 1;
            }
            BT_DEL => {
                ops.push(EditOp::Del { idx: i - 1 });
                i -= 1;
            }
            BT_INS => {
                ops.push(EditOp::Ins {
                    idx: i,
                    base: text[j - 1],
                });
                j -= 1;
            }
            _ => break,
        }
    }
    ops.reverse();
    ops
}

fn signature_for_read(read: &[u8], primer: &PrimerSeqs) -> PrimerSignature {
    let mf = primer.fwd_len;
    let mr = primer.rev_len;

    // Forward primer at the read prefix.
    let tf_len = read.len().min(mf + 8);
    let tf = &read[..tf_len];
    let ops_f = align_prefix_ops(&primer.fwd, tf);
    let mut f_edits = Vec::new();
    for op in ops_f {
        match op {
            EditOp::Sub { idx, to } => {
                let pos = idx + 1;
                f_edits.push(PrimerEdit {
                    pos,
                    kind: EditKind::Sub,
                    from: Some(primer.fwd[idx]),
                    to: Some(to.to_ascii_uppercase()),
                    three_prime: is_three_prime(pos, mf),
                });
            }
            EditOp::Del { idx } => {
                let pos = idx + 1;
                f_edits.push(PrimerEdit {
                    pos,
                    kind: EditKind::Del,
                    from: Some(primer.fwd[idx]),
                    to: None,
                    three_prime: is_three_prime(pos, mf),
                });
            }
            EditOp::Ins { idx, base } => {
                let pos = idx;
                f_edits.push(PrimerEdit {
                    pos,
                    kind: EditKind::Ins,
                    from: None,
                    to: Some(base.to_ascii_uppercase()),
                    three_prime: is_three_prime(pos, mf),
                });
            }
        }
    }

    // Reverse primer as rc(R) at the read suffix. Align reverse(rc(R)) =
    // complement(R) (in R 5'->3' order) against the reversed suffix.
    let start = read.len().saturating_sub(mr + 8);
    let tr = &read[start..];
    let tr_rev: Vec<u8> = tr.iter().rev().copied().collect();
    let pr_rev: Vec<u8> = primer.rc_rev.iter().rev().copied().collect();
    let ops_r = align_prefix_ops(&pr_rev, &tr_rev);
    let mut r_edits = Vec::new();
    for op in ops_r {
        match op {
            EditOp::Sub { idx, to } => {
                let pos = idx + 1;
                let from = complement_base(pr_rev[idx]);
                let alt = complement_base(to);
                r_edits.push(PrimerEdit {
                    pos,
                    kind: EditKind::Sub,
                    from: Some(from),
                    to: Some(alt.to_ascii_uppercase()),
                    three_prime: is_three_prime(pos, mr),
                });
            }
            EditOp::Del { idx } => {
                let pos = idx + 1;
                let from = complement_base(pr_rev[idx]);
                r_edits.push(PrimerEdit {
                    pos,
                    kind: EditKind::Del,
                    from: Some(from),
                    to: None,
                    three_prime: is_three_prime(pos, mr),
                });
            }
            EditOp::Ins { idx, base } => {
                let pos = idx;
                let alt = complement_base(base);
                r_edits.push(PrimerEdit {
                    pos,
                    kind: EditKind::Ins,
                    from: None,
                    to: Some(alt.to_ascii_uppercase()),
                    three_prime: is_three_prime(pos, mr),
                });
            }
        }
    }

    let mut sig = PrimerSignature { f_edits, r_edits };
    sig.normalize();
    sig
}

// ---------------------------------------------------------------------------
// FASTQ I/O
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct FastqRec {
    name: Vec<u8>,
    seq: Vec<u8>,
    plus: Vec<u8>,
    qual: Vec<u8>,
}

fn read_fastq_records(path: &Path) -> Result<Vec<FastqRec>> {
    if !path.exists() {
        return Ok(Vec::new());
    }
    let data =
        fs::read(path).with_context(|| format!("cannot read FASTQ file {}", path.display()))?;
    let mut lines: Vec<&[u8]> = data
        .split(|&b| b == b'\n')
        .map(|line| line.strip_suffix(b"\r").unwrap_or(line))
        .collect();
    while matches!(lines.last(), Some(l) if l.is_empty()) {
        lines.pop();
    }
    let mut out = Vec::new();
    let mut i = 0usize;
    while i < lines.len() {
        if lines[i].is_empty() {
            i += 1;
            continue;
        }
        if i + 3 >= lines.len() {
            break;
        }
        let name_line = lines[i].strip_prefix(b"@").unwrap_or(lines[i]);
        out.push(FastqRec {
            name: name_line.to_vec(),
            seq: lines[i + 1].to_vec(),
            plus: lines[i + 2].to_vec(),
            qual: lines[i + 3].to_vec(),
        });
        i += 4;
    }
    Ok(out)
}

fn append_fastq_record(buf: &mut Vec<u8>, rec: &FastqRec, tag: &str) {
    buf.push(b'@');
    buf.extend_from_slice(&rec.name);
    if !tag.is_empty() {
        buf.push(b' ');
        buf.extend_from_slice(tag.as_bytes());
    }
    buf.push(b'\n');
    buf.extend_from_slice(&rec.seq);
    buf.push(b'\n');
    if rec.plus.is_empty() {
        buf.extend_from_slice(b"+");
    } else {
        buf.extend_from_slice(&rec.plus);
    }
    buf.push(b'\n');
    buf.extend_from_slice(&rec.qual);
    buf.push(b'\n');
}

// ---------------------------------------------------------------------------
// Consensus construction
// ---------------------------------------------------------------------------

struct ConsensusResult {
    consensus: Vec<u8>,
    backbone: Vec<u8>,
    consensus_reads: u64,
    consensus_frac: f64,
}

fn base_index(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn align_global_path(query: &[u8], target: &[u8]) -> Option<(i32, String)> {
    let mut param = EdlibAlignParam::new(-1, AlignMode::Global, AlignTask::Path);
    param.set_cigar_fmt(CigarFmt::Extended);
    match rsedlib::edlib_align(query, target, &param) {
        Ok(res) if res.edit_distance >= 0 => {
            Some((res.edit_distance, res.cigar.unwrap_or_default()))
        }
        _ => None,
    }
}

fn parse_cigar(cigar: &str) -> Vec<(usize, char)> {
    let bytes = cigar.as_bytes();
    let mut runs = Vec::new();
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
            runs.push((n, op));
        }
    }
    runs
}

fn choose_backbone(seqs: &[Vec<u8>], counts: &[u64]) -> Vec<u8> {
    let mut best: Option<usize> = None;
    for (i, seq) in seqs.iter().enumerate() {
        let better = match best {
            None => true,
            Some(b) => {
                counts[i] > counts[b]
                    || (counts[i] == counts[b]
                        && (seq.len() < seqs[b].len()
                            || (seq.len() == seqs[b].len() && seq.as_slice() < seqs[b].as_slice())))
            }
        };
        if better {
            best = Some(i);
        }
    }
    best.map(|i| seqs[i].clone()).unwrap_or_default()
}

fn build_consensus(seqs: &[Vec<u8>], counts: &[u64]) -> ConsensusResult {
    let total: u64 = counts.iter().sum();
    if total == 0 || seqs.is_empty() {
        return ConsensusResult {
            consensus: Vec::new(),
            backbone: Vec::new(),
            consensus_reads: 0,
            consensus_frac: 0.0,
        };
    }
    let backbone = choose_backbone(seqs, counts);
    let l = backbone.len();

    if seqs.len() == 1 {
        return ConsensusResult {
            consensus: backbone.clone(),
            backbone,
            consensus_reads: total,
            consensus_frac: 1.0,
        };
    }

    let mut base_votes: Vec<[u64; 4]> = vec![[0; 4]; l];
    let mut del_votes: Vec<u64> = vec![0; l];
    let mut ins_votes: HashMap<usize, HashMap<Vec<u8>, u64>> = HashMap::new();
    let mut fallback = false;

    for (seq, &weight) in seqs.iter().zip(counts.iter()) {
        if seq.as_slice() == backbone.as_slice() {
            for (j, &b) in backbone.iter().enumerate() {
                if let Some(bi) = base_index(b) {
                    base_votes[j][bi] += weight;
                }
            }
            continue;
        }
        let Some((_, cigar)) = align_global_path(seq, &backbone) else {
            fallback = true;
            break;
        };
        let mut q = 0usize;
        let mut t = 0usize;
        for (n, op) in parse_cigar(&cigar) {
            match op {
                '=' | 'X' | 'M' => {
                    for _ in 0..n {
                        if t < l && q < seq.len() {
                            if let Some(bi) = base_index(seq[q]) {
                                base_votes[t][bi] += weight;
                            }
                        }
                        q += 1;
                        t += 1;
                    }
                }
                'I' => {
                    // Extra bases in the read (query) before backbone column t.
                    let end = (q + n).min(seq.len());
                    if end > q {
                        let ins = seq[q..end].to_vec();
                        *ins_votes.entry(t).or_default().entry(ins).or_insert(0) += weight;
                    }
                    q += n;
                }
                'D' => {
                    // Read lacks n backbone bases starting at column t.
                    for k in 0..n {
                        if t + k < l {
                            del_votes[t + k] += weight;
                        }
                    }
                    t += n;
                }
                _ => {
                    q += n;
                    t += n;
                }
            }
        }
    }

    if fallback {
        let top = counts.iter().copied().max().unwrap_or(0);
        return ConsensusResult {
            consensus: backbone.clone(),
            backbone,
            consensus_reads: top,
            consensus_frac: top as f64 / total as f64,
        };
    }

    let mut consensus = Vec::with_capacity(l);
    for j in 0..=l {
        if let Some(ins_map) = ins_votes.get(&j) {
            let mut best: Option<(&Vec<u8>, u64)> = None;
            let mut ins_total = 0u64;
            for (ins, &w) in ins_map {
                ins_total += w;
                let better = match best {
                    None => true,
                    Some((cur, cur_w)) => {
                        w > cur_w || (w == cur_w && ins.as_slice() < cur.as_slice())
                    }
                };
                if better {
                    best = Some((ins, w));
                }
            }
            let no_ins = total.saturating_sub(ins_total);
            if let Some((ins, w)) = best {
                if w > no_ins {
                    consensus.extend_from_slice(ins);
                }
            }
        }
        if j == l {
            break;
        }
        let max_base = base_votes[j].iter().copied().max().unwrap_or(0);
        if del_votes[j] > max_base {
            continue;
        }
        let mut chosen = backbone[j];
        let mut best_vote = 0u64;
        // Prefer the backbone base on ties, then A/C/G/T order.
        if let Some(bi) = base_index(backbone[j]) {
            if base_votes[j][bi] == max_base && max_base > 0 {
                chosen = backbone[j];
                best_vote = max_base;
            }
        }
        if best_vote == 0 {
            for (bi, &b) in [b'A', b'C', b'G', b'T'].iter().enumerate() {
                if base_votes[j][bi] > best_vote {
                    best_vote = base_votes[j][bi];
                    chosen = b;
                }
            }
        }
        consensus.push(chosen);
    }

    // Alignment-based support towards the consensus.
    let mut supported = 0u64;
    for (seq, &weight) in seqs.iter().zip(counts.iter()) {
        if seq.as_slice() == consensus.as_slice() {
            supported += weight;
            continue;
        }
        let maxlen = seq.len().max(consensus.len()).max(1);
        let k = ((1.0 - CONSENSUS_SUPPORT_IDENTITY) * maxlen as f64).floor() as i32 + 1;
        let param = EdlibAlignParam::new(k, AlignMode::Global, AlignTask::Distance);
        let ok = match rsedlib::edlib_align(seq, &consensus, &param) {
            Ok(res) if res.edit_distance >= 0 => {
                let identity = 1.0 - res.edit_distance as f64 / maxlen as f64;
                identity + 1e-12 >= CONSENSUS_SUPPORT_IDENTITY
            }
            _ => false,
        };
        if ok {
            supported += weight;
        }
    }

    ConsensusResult {
        consensus,
        backbone,
        consensus_reads: supported,
        consensus_frac: supported as f64 / total as f64,
    }
}

// ---------------------------------------------------------------------------
// Main-vs-cluster SSR-aware comparison
// ---------------------------------------------------------------------------

fn ssr_regions(seq: &[u8]) -> Vec<(usize, usize)> {
    let Ok(s) = std::str::from_utf8(seq) else {
        return Vec::new();
    };
    let Ok(hits) = ssr::find_ssr_hits(s) else {
        return Vec::new();
    };
    let params = MeasureParams::default();
    let specs = crate::measure::build_region_specs(s, &hits, &params);
    specs.iter().map(|r| (r.start, r.end)).collect()
}

fn in_regions(pos: usize, regions: &[(usize, usize)]) -> bool {
    regions.iter().any(|&(s, e)| pos >= s && pos < e)
}

fn in_regions_boundary(pos: usize, seq_len: usize, regions: &[(usize, usize)]) -> bool {
    if in_regions(pos, regions) {
        return true;
    }
    if pos > 0 && in_regions(pos - 1, regions) {
        return true;
    }
    if seq_len > 0 && pos < seq_len && in_regions(pos, regions) {
        return true;
    }
    false
}

fn in_primer_zone(pos: usize, seq_len: usize, fwd_len: usize, rev_len: usize) -> bool {
    let slack = 2usize;
    let left = pos < fwd_len + slack;
    let right = seq_len > 0 && pos + rev_len + slack >= seq_len;
    left || right
}

#[derive(Clone, Debug, Default)]
struct DiffFeatures {
    identity_to_main: f64,
    non_ssr_identity: f64,
    non_ssr_diffs: usize,
    non_primer_non_ssr_diffs: usize,
    non_ssr_cols: usize,
}

fn expand_regions(
    regions: &[(usize, usize)],
    seq_len: usize,
    margin: usize,
) -> Vec<(usize, usize)> {
    regions
        .iter()
        .map(|&(s, e)| {
            let lo = s.saturating_sub(margin);
            let hi = e.saturating_add(margin).min(seq_len);
            (lo, hi)
        })
        .collect()
}

fn compare_to_main(
    main_seq: &[u8],
    cluster_seq: &[u8],
    main_ssr: &[(usize, usize)],
    cluster_ssr: &[(usize, usize)],
    fwd_len: usize,
    rev_len: usize,
) -> DiffFeatures {
    let main_len = main_seq.len();
    let cluster_len = cluster_seq.len();
    if main_len == 0 || cluster_len == 0 || main_seq == cluster_seq {
        let ssr_cols: usize = main_ssr.iter().map(|&(s, e)| e.saturating_sub(s)).sum();
        return DiffFeatures {
            identity_to_main: 1.0,
            non_ssr_identity: 1.0,
            non_ssr_diffs: 0,
            non_primer_non_ssr_diffs: 0,
            non_ssr_cols: main_len.saturating_sub(ssr_cols),
        };
    }
    let Some((ed, cigar)) = align_global_path(main_seq, cluster_seq) else {
        return DiffFeatures {
            identity_to_main: 0.0,
            non_ssr_identity: 0.0,
            non_ssr_diffs: main_len.max(cluster_len),
            non_primer_non_ssr_diffs: main_len.max(cluster_len),
            non_ssr_cols: main_len.max(cluster_len),
        };
    };

    // Tandem-repeat boundaries are alignment-ambiguous; mask a small margin
    // around each SSR interval so repeat-unit shifts are not counted as
    // flank differences.
    let main_ssr_mask = expand_regions(main_ssr, main_len, SSR_BOUNDARY_MARGIN);
    let cluster_ssr_mask = expand_regions(cluster_ssr, cluster_len, SSR_BOUNDARY_MARGIN);

    let mut qi = 0usize; // main coordinate
    let mut ti = 0usize; // cluster coordinate
    let mut non_ssr_diffs = 0usize;
    let mut non_primer_non_ssr_diffs = 0usize;
    let mut non_ssr_cols = 0usize;

    for (n, op) in parse_cigar(&cigar) {
        match op {
            '=' | 'X' | 'M' => {
                for _ in 0..n {
                    let ssr = in_regions(qi, &main_ssr_mask) || in_regions(ti, &cluster_ssr_mask);
                    if !ssr {
                        let primer = in_primer_zone(qi, main_len, fwd_len, rev_len)
                            || in_primer_zone(ti, cluster_len, fwd_len, rev_len);
                        non_ssr_cols += 1;
                        if op == 'X' {
                            non_ssr_diffs += 1;
                            if !primer {
                                non_primer_non_ssr_diffs += 1;
                            }
                        }
                    }
                    qi += 1;
                    ti += 1;
                }
            }
            'I' => {
                // Insertion in query (main) relative to target (cluster).
                for _ in 0..n {
                    let ssr = in_regions(qi, &main_ssr_mask)
                        || in_regions_boundary(ti, cluster_len, &cluster_ssr_mask);
                    if !ssr {
                        let primer = in_primer_zone(qi, main_len, fwd_len, rev_len)
                            || in_primer_zone(
                                ti.min(cluster_len.saturating_sub(1)),
                                cluster_len,
                                fwd_len,
                                rev_len,
                            );
                        non_ssr_cols += 1;
                        non_ssr_diffs += 1;
                        if !primer {
                            non_primer_non_ssr_diffs += 1;
                        }
                    }
                    qi += 1;
                }
            }
            'D' => {
                // Insertion in target (cluster) relative to query (main).
                for _ in 0..n {
                    let ssr = in_regions_boundary(qi, main_len, &main_ssr_mask)
                        || in_regions(ti, &cluster_ssr_mask);
                    if !ssr {
                        let primer = in_primer_zone(
                            qi.min(main_len.saturating_sub(1)),
                            main_len,
                            fwd_len,
                            rev_len,
                        ) || in_primer_zone(ti, cluster_len, fwd_len, rev_len);
                        non_ssr_cols += 1;
                        non_ssr_diffs += 1;
                        if !primer {
                            non_primer_non_ssr_diffs += 1;
                        }
                    }
                    ti += 1;
                }
            }
            _ => {
                qi += n;
                ti += n;
            }
        }
    }

    let max_len = main_len.max(cluster_len) as f64;
    let identity_to_main = if max_len > 0.0 {
        (1.0 - ed as f64 / max_len).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let non_ssr_identity = if non_ssr_cols > 0 {
        (1.0 - non_ssr_diffs as f64 / non_ssr_cols as f64).clamp(0.0, 1.0)
    } else {
        1.0
    };
    DiffFeatures {
        identity_to_main,
        non_ssr_identity,
        non_ssr_diffs,
        non_primer_non_ssr_diffs,
        non_ssr_cols,
    }
}

// ---------------------------------------------------------------------------
// Cross-sample statistics
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, Default)]
struct SigAccum {
    any_loci: usize,
    cluster_loci: usize,
    ratios: Vec<f64>,
}

#[derive(Clone, Debug)]
struct RatioStats {
    cross_sample_presence: f64,
    present_cluster_loci: usize,
    allelic_band_fraction: f64,
    ratio_flag: String,
    max_ratio: f64,
    min_ratio: f64,
    median_ratio: f64,
}

fn finalize_ratio_stats(acc: &SigAccum, loci_with_reads: usize) -> RatioStats {
    let presence = if loci_with_reads > 0 {
        acc.any_loci as f64 / loci_with_reads as f64
    } else {
        0.0
    };
    let mut ratios = acc.ratios.clone();
    ratios.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = ratios.len();
    let (min_ratio, max_ratio, median_ratio) = if n == 0 {
        (0.0, 0.0, 0.0)
    } else {
        (ratios[0], ratios[n - 1], ratios[n / 2])
    };
    let band_count = ratios
        .iter()
        .filter(|&&r| {
            (RATIO_BAND_HET_LO..=RATIO_BAND_HET_HI).contains(&r) || r >= RATIO_BAND_HOM_LO
        })
        .count();
    let band_frac = if n > 0 {
        band_count as f64 / n as f64
    } else {
        0.0
    };
    let flag = if n == 0 {
        "none"
    } else if band_frac >= 0.5 {
        "allelic_segregation"
    } else {
        "continuous"
    };
    RatioStats {
        cross_sample_presence: presence,
        present_cluster_loci: n,
        allelic_band_fraction: band_frac,
        ratio_flag: flag.to_string(),
        max_ratio,
        min_ratio,
        median_ratio,
    }
}

fn non_ssr_diff_allowance(non_ssr_cols: usize) -> usize {
    ((NON_SSR_DIFF_RATE_ALLOWANCE * non_ssr_cols as f64).floor() as usize).max(1)
}

/// Pure classification rule used by the stage and unit tests.
fn classify_cluster(
    is_exact: bool,
    cluster_n: u64,
    consensus_frac: f64,
    signature_frac: f64,
    identity_to_main: f64,
    non_ssr_identity: f64,
    non_ssr_diffs: usize,
    non_primer_non_ssr_diffs: usize,
    non_ssr_cols: usize,
    stats: &RatioStats,
    params: &PrimerClusterParams,
) -> (Classification, String) {
    if is_exact {
        return (
            Classification::Main,
            "exact primer match; retained in main locus genotyping".to_string(),
        );
    }
    if cluster_n < params.min_reads as u64 {
        return (
            Classification::Noise,
            format!(
                "cluster_n={} < primer_cluster_min_reads={}",
                cluster_n, params.min_reads
            ),
        );
    }
    if consensus_frac < params.consensus_frac {
        return (
            Classification::Noise,
            format!(
                "consensus_frac={:.4} < primer_cluster_consensus_frac={:.2}",
                consensus_frac, params.consensus_frac
            ),
        );
    }
    if signature_frac < params.signature_frac {
        return (
            Classification::Noise,
            format!(
                "signature_frac={:.4} < primer_cluster_signature_frac={:.2}",
                signature_frac, params.signature_frac
            ),
        );
    }

    let allowance = non_ssr_diff_allowance(non_ssr_cols);
    let non_ssr_significant = non_primer_non_ssr_diffs > allowance;
    let divergent = non_ssr_identity <= params.paralog_identity || non_ssr_significant;
    if divergent {
        let why = if non_ssr_identity <= params.paralog_identity {
            format!(
                "non_ssr_identity={:.4} <= paralog_identity={:.2}",
                non_ssr_identity, params.paralog_identity
            )
        } else {
            format!(
                "non_primer_non_ssr_diffs={} > allowance={} (non_ssr_identity={:.4})",
                non_primer_non_ssr_diffs, allowance, non_ssr_identity
            )
        };
        return (
            Classification::ParalogOffTarget,
            format!(
                "{why}; full identity_to_main={:.4}; non_ssr_diffs={}; cross_sample_presence={:.3}; ratio_distribution={}",
                identity_to_main, non_ssr_diffs, stats.cross_sample_presence, stats.ratio_flag
            ),
        );
    }

    let continuous = stats.ratio_flag == "continuous";
    let high_presence = stats.cross_sample_presence >= params.cross_sample_presence;
    if high_presence && continuous {
        return (
            Classification::ParalogOffTarget,
            format!(
                "cross_sample_presence={:.3} >= {:.2} with ratio_distribution=continuous (ratios {:.3}-{:.3}, median {:.3}); non_ssr_identity={:.4}",
                stats.cross_sample_presence,
                params.cross_sample_presence,
                stats.min_ratio,
                stats.max_ratio,
                stats.median_ratio,
                non_ssr_identity
            ),
        );
    }
    if continuous && stats.present_cluster_loci >= 2 {
        return (
            Classification::ParalogOffTarget,
            format!(
                "ratios fluctuate continuously across {} samples ({:.3}-{:.3}, median {:.3}; allelic_band_fraction={:.2}) without allelic segregation; non_ssr_identity={:.4}",
                stats.present_cluster_loci,
                stats.min_ratio,
                stats.max_ratio,
                stats.median_ratio,
                stats.allelic_band_fraction,
                non_ssr_identity
            ),
        );
    }

    let has_allelic_evidence =
        stats.ratio_flag == "allelic_segregation" || stats.allelic_band_fraction >= 0.5;
    let homologous = non_ssr_identity >= params.allele_identity;
    let diffs_confined = !non_ssr_significant;
    if homologous && diffs_confined && has_allelic_evidence {
        return (
            Classification::CandidateAllele,
            format!(
                "non_ssr_identity={:.4} >= allele_identity={:.2}; non_primer_non_ssr_diffs={} <= allowance={}; ratio_distribution={} (band_frac={:.2}, ratios {:.3}-{:.3}); retained for SSR measurement",
                non_ssr_identity,
                params.allele_identity,
                non_primer_non_ssr_diffs,
                allowance,
                stats.ratio_flag,
                stats.allelic_band_fraction,
                stats.min_ratio,
                stats.max_ratio
            ),
        );
    }

    (
        Classification::Review,
        format!(
            "no rule matched: non_ssr_identity={:.4}, non_primer_non_ssr_diffs={} (allowance={}), cross_sample_presence={:.3}, ratio_distribution={} (band_frac={:.2}, present_cluster_loci={}); sent to manual review",
            non_ssr_identity,
            non_primer_non_ssr_diffs,
            allowance,
            stats.cross_sample_presence,
            stats.ratio_flag,
            stats.allelic_band_fraction,
            stats.present_cluster_loci
        ),
    )
}

// ---------------------------------------------------------------------------
// Per-locus analysis structures
// ---------------------------------------------------------------------------

struct RawGroup {
    signature: PrimerSignature,
    signature_str: String,
    seqs: Vec<Vec<u8>>,
    counts: Vec<u64>,
    total: u64,
}

#[derive(Clone, Debug)]
struct ClusterInfo {
    cluster_id: String,
    signature: PrimerSignature,
    signature_str: String,
    class: &'static str,
    n_reads: u64,
    consensus: Vec<u8>,
    backbone: Vec<u8>,
    /// Representative sequences from the cluster (used for the exact/main
    /// cluster so a mismatch cluster can be compared against the closest
    /// allele/template present in the same locus).
    variant_refs: Vec<Vec<u8>>,
    consensus_reads: u64,
    consensus_frac: f64,
    signature_frac: f64,
}

#[derive(Clone, Debug)]
struct LocusAnalysis {
    barcode: String,
    primer: String,
    total_reads: u64,
    clusters: Vec<ClusterInfo>,
}

fn top_variant_refs(seqs: &[Vec<u8>], counts: &[u64], max: usize) -> Vec<Vec<u8>> {
    let mut idxs: Vec<usize> = (0..seqs.len()).collect();
    idxs.sort_by(|&a, &b| {
        counts[b]
            .cmp(&counts[a])
            .then_with(|| seqs[a].len().cmp(&seqs[b].len()))
            .then_with(|| seqs[a].cmp(&seqs[b]))
    });
    idxs.truncate(max);
    idxs.into_iter().map(|i| seqs[i].clone()).collect()
}

fn analyze_locus(
    barcode: &str,
    primer_name: &str,
    path: &Path,
    primer: &PrimerSeqs,
) -> Result<LocusAnalysis> {
    let records = read_fastq_records(path)?;
    let total_reads = records.len() as u64;
    if total_reads == 0 {
        return Ok(LocusAnalysis {
            barcode: barcode.to_string(),
            primer: primer_name.to_string(),
            total_reads: 0,
            clusters: Vec::new(),
        });
    }

    let exact_sig = PrimerSignature::exact();
    let exact_str = exact_sig.canonical();
    let mut groups: Vec<RawGroup> = Vec::new();
    let mut sig_index: HashMap<String, usize> = HashMap::new();
    let mut seq_cache: HashMap<Vec<u8>, (usize, usize)> = HashMap::new();

    for rec in records {
        if let Some(&(g, u)) = seq_cache.get(rec.seq.as_slice()) {
            groups[g].counts[u] += 1;
            groups[g].total += 1;
            continue;
        }
        let sig = signature_for_read(&rec.seq, primer);
        let sstr = sig.canonical();
        let g = if let Some(&idx) = sig_index.get(&sstr) {
            idx
        } else {
            let idx = groups.len();
            sig_index.insert(sstr.clone(), idx);
            groups.push(RawGroup {
                signature: sig,
                signature_str: sstr,
                seqs: Vec::new(),
                counts: Vec::new(),
                total: 0,
            });
            idx
        };
        let u = groups[g].seqs.len();
        groups[g].seqs.push(rec.seq.clone());
        groups[g].counts.push(1);
        groups[g].total += 1;
        seq_cache.insert(rec.seq, (g, u));
    }

    let exact_sig_idx = sig_index.get(&exact_str).copied();
    let mut order: Vec<usize> = (0..groups.len()).collect();
    order.sort_by(|&a, &b| {
        let a_exact = Some(a) == exact_sig_idx;
        let b_exact = Some(b) == exact_sig_idx;
        b_exact
            .cmp(&a_exact)
            .then_with(|| groups[a].signature_str.cmp(&groups[b].signature_str))
    });

    let mut clusters = Vec::with_capacity(order.len());
    let mut m_idx = 0usize;
    for gi in order {
        let group = &groups[gi];
        let is_exact = Some(gi) == exact_sig_idx;
        let cluster_id = if is_exact {
            "exact".to_string()
        } else {
            m_idx += 1;
            format!("m{m_idx}")
        };
        let cons = build_consensus(&group.seqs, &group.counts);
        let variant_refs = if is_exact {
            top_variant_refs(&group.seqs, &group.counts, 8)
        } else {
            Vec::new()
        };
        clusters.push(ClusterInfo {
            cluster_id,
            signature: group.signature.clone(),
            signature_str: group.signature_str.clone(),
            class: if is_exact { "EXACT" } else { "MISMATCH" },
            n_reads: group.total,
            consensus: cons.consensus,
            backbone: cons.backbone,
            variant_refs,
            consensus_reads: cons.consensus_reads,
            consensus_frac: cons.consensus_frac,
            signature_frac: 1.0,
        });
    }

    Ok(LocusAnalysis {
        barcode: barcode.to_string(),
        primer: primer_name.to_string(),
        total_reads,
        clusters,
    })
}

#[derive(Clone, Debug)]
struct ClusterResult {
    cluster_id: String,
    signature: PrimerSignature,
    signature_str: String,
    class: &'static str,
    n_reads: u64,
    frac_of_locus: f64,
    consensus: Vec<u8>,
    consensus_len: usize,
    consensus_reads: u64,
    consensus_frac: f64,
    signature_frac: f64,
    identity_to_main: f64,
    non_ssr_identity: f64,
    non_ssr_diffs: usize,
    non_primer_non_ssr_diffs: usize,
    cross_sample_presence: f64,
    ratio_distribution_flag: String,
    allelic_band_fraction: f64,
    max_ratio: f64,
    present_cluster_loci: usize,
    classification: Classification,
    reason: String,
}

#[derive(Clone, Debug)]
struct LocusResult {
    barcode: String,
    primer: String,
    total_reads: u64,
    clusters: Vec<ClusterResult>,
}

fn feature_is_better(a: &DiffFeatures, b: &DiffFeatures) -> bool {
    if a.non_primer_non_ssr_diffs != b.non_primer_non_ssr_diffs {
        return a.non_primer_non_ssr_diffs < b.non_primer_non_ssr_diffs;
    }
    if a.non_ssr_diffs != b.non_ssr_diffs {
        return a.non_ssr_diffs < b.non_ssr_diffs;
    }
    a.identity_to_main > b.identity_to_main
}

fn classify_locus(
    analysis: &LocusAnalysis,
    primer: &PrimerSeqs,
    ratio_map: &HashMap<(String, String), RatioStats>,
    params: &PrimerClusterParams,
) -> LocusResult {
    let total = analysis.total_reads;
    let exact_idx = analysis.clusters.iter().position(|c| c.class == "EXACT");
    // Use the exact-match cluster as the main reference only when it is a
    // supported cluster; otherwise fall back to the dominant cluster.
    let main_idx = match exact_idx {
        Some(i) if analysis.clusters[i].n_reads >= params.min_reads as u64 => Some(i),
        _ => analysis
            .clusters
            .iter()
            .enumerate()
            .max_by(|(i, a), (j, b)| {
                a.n_reads
                    .cmp(&b.n_reads)
                    .then_with(|| a.class.cmp(&b.class))
                    .then_with(|| b.cluster_id.cmp(&a.cluster_id))
                    .then_with(|| j.cmp(i))
            })
            .map(|(i, _)| i)
            .or(exact_idx),
    };
    let main_refs: Vec<Vec<u8>> = match main_idx {
        Some(mi) => {
            let m = &analysis.clusters[mi];
            if m.variant_refs.is_empty() {
                vec![m.backbone.clone()]
            } else {
                m.variant_refs.clone()
            }
        }
        None => Vec::new(),
    };
    let primary_ref = main_refs.first().cloned().unwrap_or_default();
    let mut main_ssr_cache: Vec<Option<Vec<(usize, usize)>>> = vec![None; main_refs.len()];
    let primary_ssr = if main_refs.is_empty() {
        Vec::new()
    } else {
        let regs = ssr_regions(&main_refs[0]);
        main_ssr_cache[0] = Some(regs.clone());
        regs
    };
    let ssr_cols: usize = primary_ssr.iter().map(|&(s, e)| e.saturating_sub(s)).sum();
    let main_non_ssr_cols = primary_ref.len().saturating_sub(ssr_cols);

    let exact_stats = RatioStats {
        cross_sample_presence: 1.0,
        present_cluster_loci: 0,
        allelic_band_fraction: 0.0,
        ratio_flag: "exact".to_string(),
        max_ratio: 0.0,
        min_ratio: 0.0,
        median_ratio: 0.0,
    };
    let self_features = DiffFeatures {
        identity_to_main: 1.0,
        non_ssr_identity: 1.0,
        non_ssr_diffs: 0,
        non_primer_non_ssr_diffs: 0,
        non_ssr_cols: main_non_ssr_cols,
    };

    let mut clusters = Vec::with_capacity(analysis.clusters.len());
    for (idx, cl) in analysis.clusters.iter().enumerate() {
        let is_exact = cl.class == "EXACT";
        let frac = if total > 0 {
            cl.n_reads as f64 / total as f64
        } else {
            0.0
        };
        let stats = if is_exact {
            exact_stats.clone()
        } else {
            ratio_map
                .get(&(analysis.primer.clone(), cl.signature_str.clone()))
                .cloned()
                .unwrap_or(RatioStats {
                    cross_sample_presence: 0.0,
                    present_cluster_loci: 0,
                    allelic_band_fraction: 0.0,
                    ratio_flag: "none".to_string(),
                    max_ratio: 0.0,
                    min_ratio: 0.0,
                    median_ratio: 0.0,
                })
        };
        let features = if is_exact || Some(idx) == main_idx {
            self_features.clone()
        } else {
            let cluster_ssr = ssr_regions(&cl.consensus);
            let noise_like = cl.n_reads < params.min_reads as u64
                || cl.consensus_frac < params.consensus_frac
                || cl.signature_frac < params.signature_frac;
            if noise_like || main_refs.is_empty() {
                compare_to_main(
                    &primary_ref,
                    &cl.consensus,
                    &primary_ssr,
                    &cluster_ssr,
                    primer.fwd_len,
                    primer.rev_len,
                )
            } else {
                let mut best: Option<DiffFeatures> = None;
                for (ri, refseq) in main_refs.iter().enumerate() {
                    if main_ssr_cache[ri].is_none() {
                        main_ssr_cache[ri] = Some(ssr_regions(refseq));
                    }
                    let ref_ssr = main_ssr_cache[ri].as_ref().unwrap();
                    let f = compare_to_main(
                        refseq,
                        &cl.consensus,
                        ref_ssr,
                        &cluster_ssr,
                        primer.fwd_len,
                        primer.rev_len,
                    );
                    let better = match &best {
                        None => true,
                        Some(cur) => feature_is_better(&f, cur),
                    };
                    if better {
                        best = Some(f);
                    }
                }
                best.unwrap_or(self_features.clone())
            }
        };

        let (classification, reason) = classify_cluster(
            is_exact,
            cl.n_reads,
            cl.consensus_frac,
            cl.signature_frac,
            features.identity_to_main,
            features.non_ssr_identity,
            features.non_ssr_diffs,
            features.non_primer_non_ssr_diffs,
            features.non_ssr_cols,
            &stats,
            params,
        );

        clusters.push(ClusterResult {
            cluster_id: cl.cluster_id.clone(),
            signature: cl.signature.clone(),
            signature_str: cl.signature_str.clone(),
            class: cl.class,
            n_reads: cl.n_reads,
            frac_of_locus: frac,
            consensus: cl.consensus.clone(),
            consensus_len: cl.consensus.len(),
            consensus_reads: cl.consensus_reads,
            consensus_frac: cl.consensus_frac,
            signature_frac: cl.signature_frac,
            identity_to_main: features.identity_to_main,
            non_ssr_identity: features.non_ssr_identity,
            non_ssr_diffs: features.non_ssr_diffs,
            non_primer_non_ssr_diffs: features.non_primer_non_ssr_diffs,
            cross_sample_presence: stats.cross_sample_presence,
            ratio_distribution_flag: stats.ratio_flag.clone(),
            allelic_band_fraction: stats.allelic_band_fraction,
            max_ratio: stats.max_ratio,
            present_cluster_loci: stats.present_cluster_loci,
            classification,
            reason,
        });
    }

    LocusResult {
        barcode: analysis.barcode.clone(),
        primer: analysis.primer.clone(),
        total_reads: total,
        clusters,
    }
}

// ---------------------------------------------------------------------------
// Output directory handling / public entry point
// ---------------------------------------------------------------------------

const OWNED_FILES: [&str; 3] = [
    "primer_clusters.tsv",
    "primer_consensus.fasta",
    "primer_cluster_qc.json",
];
const OWNED_DIRS: [&str; 3] = ["filtered", "offtarget", "review"];

/// Validates the primer-cluster output directory using the pipeline's
/// `--force` semantics (non-empty directories require `--force`).
pub fn validate_output_dir(dir: &Path, force: bool) -> Result<()> {
    if dir.exists() {
        if !dir.is_dir() {
            bail!(
                "primer-cluster output path exists and is not a directory: {}",
                dir.display()
            );
        }
        let mut entries = fs::read_dir(dir).with_context(|| {
            format!(
                "cannot read primer-cluster output directory {}",
                dir.display()
            )
        })?;
        if entries.next().is_some() && !force {
            bail!(
                "primer-cluster output directory is not empty: {} (use --force to overwrite)",
                dir.display()
            );
        }
    }
    Ok(())
}

fn prepare_output_dir(dir: &Path, force: bool) -> Result<()> {
    validate_output_dir(dir, force)?;
    if !dir.exists() {
        fs::create_dir_all(dir).with_context(|| {
            format!(
                "cannot create primer-cluster output directory {}",
                dir.display()
            )
        })?;
    }
    if force {
        for name in OWNED_FILES {
            let p = dir.join(name);
            if p.exists() {
                fs::remove_file(&p).with_context(|| format!("cannot remove {}", p.display()))?;
            }
        }
        for name in OWNED_DIRS {
            let p = dir.join(name);
            if p.is_dir() {
                fs::remove_dir_all(&p).with_context(|| format!("cannot remove {}", p.display()))?;
            } else if p.exists() {
                fs::remove_file(&p).with_context(|| format!("cannot remove {}", p.display()))?;
            }
        }
    }
    for name in OWNED_DIRS {
        let p = dir.join(name);
        fs::create_dir_all(&p).with_context(|| format!("cannot create {}", p.display()))?;
    }
    Ok(())
}

pub struct PrimerClusterRun {
    pub filtered_dir: PathBuf,
    pub offtarget_dir: PathBuf,
    pub review_dir: PathBuf,
    pub total_reads: u64,
    pub offtarget_reads: u64,
    pub noise_reads: u64,
    pub candidate_reads: u64,
    pub review_reads: u64,
    pub main_reads: u64,
}

/// Runs the primer mismatch cluster stage for one run (one invocation over all
/// barcodes/primer pairs in `primers`).
#[allow(clippy::too_many_arguments)]
pub fn run(
    primer_file: &Path,
    amplicut_dir: &Path,
    barcodes: &[BarcodeFastq],
    primers: &[String],
    out_dir: &Path,
    run_label: &str,
    params: &PrimerClusterParams,
    force: bool,
) -> Result<PrimerClusterRun> {
    prepare_output_dir(out_dir, force)?;
    let primer_seqs = load_primer_seqs(primer_file, primers)?;

    let mut tasks: Vec<(String, String, PathBuf)> =
        Vec::with_capacity(barcodes.len() * primers.len());
    for bc in barcodes {
        for primer in primers {
            tasks.push((
                bc.barcode.clone(),
                primer.clone(),
                locus_fastq(amplicut_dir, &bc.barcode, primer),
            ));
        }
    }
    log::info!("primer-cluster stage: analyzing {} locus(ies)", tasks.len());

    // Pass A: per-locus signatures, clusters and consensus.
    let analyses: Vec<LocusAnalysis> = tasks
        .par_iter()
        .map(|(barcode, primer_name, path)| {
            let primer = primer_seqs
                .get(primer_name)
                .ok_or_else(|| anyhow!("missing primer sequence for '{primer_name}'"))?;
            analyze_locus(barcode, primer_name, path, primer).with_context(|| {
                format!("primer-cluster locus barcode={barcode} primer={primer_name}")
            })
        })
        .collect::<Result<Vec<_>>>()?;

    // Cross-sample statistics per primer + signature (within this run only).
    let mut loci_with_reads_by_primer: HashMap<String, usize> = HashMap::new();
    let mut sig_acc: HashMap<(String, String), SigAccum> = HashMap::new();
    for an in &analyses {
        if an.total_reads > 0 {
            *loci_with_reads_by_primer
                .entry(an.primer.clone())
                .or_insert(0) += 1;
        }
        for cl in &an.clusters {
            if cl.class == "EXACT" {
                continue;
            }
            let key = (an.primer.clone(), cl.signature_str.clone());
            let entry = sig_acc.entry(key).or_default();
            entry.any_loci += 1;
            if cl.n_reads >= params.min_reads as u64 && an.total_reads > 0 {
                entry.cluster_loci += 1;
                entry.ratios.push(cl.n_reads as f64 / an.total_reads as f64);
            }
        }
    }
    let mut ratio_map: HashMap<(String, String), RatioStats> = HashMap::new();
    for (key, acc) in &sig_acc {
        let denom = loci_with_reads_by_primer.get(&key.0).copied().unwrap_or(0);
        ratio_map.insert(key.clone(), finalize_ratio_stats(acc, denom));
    }

    // Classification pass.
    let mut results: Vec<LocusResult> = analyses
        .par_iter()
        .map(|an| {
            let primer = primer_seqs
                .get(&an.primer)
                .expect("primer sequence checked in pass A");
            classify_locus(an, primer, &ratio_map, params)
        })
        .collect();
    results.sort_by(|a, b| {
        (a.barcode.as_str(), a.primer.as_str()).cmp(&(b.barcode.as_str(), b.primer.as_str()))
    });

    // Pass B: write filtered / off-target / review FASTQs.
    let filtered_dir = out_dir.join("filtered");
    let offtarget_dir = out_dir.join("offtarget");
    let review_dir = out_dir.join("review");
    results.par_iter().try_for_each(|res| -> Result<()> {
        let primer = primer_seqs
            .get(&res.primer)
            .expect("primer sequence checked in pass A");
        let src = locus_fastq(amplicut_dir, &res.barcode, &res.primer);
        if !src.exists() {
            return Ok(());
        }
        let records = read_fastq_records(&src)?;
        let mut cls_map: HashMap<String, Classification> = HashMap::new();
        for cl in &res.clusters {
            cls_map.insert(cl.signature_str.clone(), cl.classification);
        }
        let mut filtered_buf = Vec::new();
        let mut offtarget_buf = Vec::new();
        let mut review_buf = Vec::new();
        let mut sig_cache: HashMap<Vec<u8>, (PrimerSignature, Classification)> = HashMap::new();

        for rec in &records {
            let (sig, cls) = if let Some(hit) = sig_cache.get(rec.seq.as_slice()) {
                hit.clone()
            } else {
                let sig = signature_for_read(&rec.seq, primer);
                let sstr = sig.canonical();
                let c = if sig.is_exact() {
                    Classification::Main
                } else {
                    *cls_map.get(&sstr).unwrap_or(&Classification::Main)
                };
                sig_cache.insert(rec.seq.clone(), (sig.clone(), c));
                (sig, c)
            };
            let tag = format!(
                "primer={} primer_class={} edit_count={} signature={} edit_positions={}",
                res.primer,
                cls.as_str(),
                sig.edit_count(),
                sig.canonical(),
                sig.positions_string()
            );
            if cls.is_kept(params.review_in_genotyping) {
                append_fastq_record(&mut filtered_buf, rec, &tag);
            } else {
                match cls {
                    Classification::ParalogOffTarget => {
                        append_fastq_record(&mut offtarget_buf, rec, &tag)
                    }
                    Classification::Review => append_fastq_record(&mut review_buf, rec, &tag),
                    _ => {}
                }
            }
        }
        let file_name = format!("{}__{}.fastq", res.barcode, res.primer);
        fs::write(filtered_dir.join(&file_name), &filtered_buf)
            .with_context(|| format!("cannot write filtered FASTQ for {file_name}"))?;
        if !offtarget_buf.is_empty() {
            fs::write(offtarget_dir.join(&file_name), &offtarget_buf)
                .with_context(|| format!("cannot write off-target FASTQ for {file_name}"))?;
        }
        if !review_buf.is_empty() {
            fs::write(review_dir.join(&file_name), &review_buf)
                .with_context(|| format!("cannot write review FASTQ for {file_name}"))?;
        }
        Ok(())
    })?;

    // Summary counters.
    let mut counts_by_cls: HashMap<Classification, u64> = HashMap::new();
    let mut clusters_by_cls: HashMap<Classification, u64> = HashMap::new();
    let mut loci_with_off = 0u64;
    let mut loci_with_cand = 0u64;
    let mut loci_with_review = 0u64;
    let mut loci_with_noise = 0u64;
    let mut total_reads = 0u64;
    for res in &results {
        total_reads += res.total_reads;
        let mut has_off = false;
        let mut has_cand = false;
        let mut has_review = false;
        let mut has_noise = false;
        for cl in &res.clusters {
            *counts_by_cls.entry(cl.classification).or_insert(0) += cl.n_reads;
            *clusters_by_cls.entry(cl.classification).or_insert(0) += 1;
            match cl.classification {
                Classification::ParalogOffTarget => has_off = true,
                Classification::CandidateAllele => has_cand = true,
                Classification::Review => has_review = true,
                Classification::Noise => has_noise = true,
                Classification::Main => {}
            }
        }
        loci_with_off += u64::from(has_off);
        loci_with_cand += u64::from(has_cand);
        loci_with_review += u64::from(has_review);
        loci_with_noise += u64::from(has_noise);
    }
    let get_count = |cls: Classification| -> u64 { counts_by_cls.get(&cls).copied().unwrap_or(0) };
    let main_reads = get_count(Classification::Main);
    let offtarget_reads = get_count(Classification::ParalogOffTarget);
    let noise_reads = get_count(Classification::Noise);
    let candidate_reads = get_count(Classification::CandidateAllele);
    let review_reads = get_count(Classification::Review);

    write_clusters_tsv(out_dir, run_label, &results)?;
    write_consensus_fasta(out_dir, &results)?;
    write_qc_json(
        out_dir,
        run_label,
        params,
        &results,
        &counts_by_cls,
        &clusters_by_cls,
        &loci_with_reads_by_primer,
        &loci_with_reads_by_primer,
        &ratio_map,
        loci_with_off,
        loci_with_cand,
        loci_with_review,
        loci_with_noise,
        total_reads,
    )?;

    log::info!(
        "primer-cluster stage: {} reads (MAIN {}, OFFTARGET {}, NOISE {}, CANDIDATE {}, REVIEW {}); filtered -> {}",
        total_reads,
        main_reads,
        offtarget_reads,
        noise_reads,
        candidate_reads,
        review_reads,
        filtered_dir.display()
    );

    Ok(PrimerClusterRun {
        filtered_dir,
        offtarget_dir,
        review_dir,
        total_reads,
        offtarget_reads,
        noise_reads,
        candidate_reads,
        review_reads,
        main_reads,
    })
}

fn write_clusters_tsv(out_dir: &Path, run_label: &str, results: &[LocusResult]) -> Result<()> {
    let path = out_dir.join("primer_clusters.tsv");
    let file = File::create(&path).with_context(|| format!("create {}", path.display()))?;
    let mut w = BufWriter::new(file);
    writeln!(
        w,
        "run\tsample\tprimer\tcluster_id\tclass\tn_reads\tfrac_of_locus\tmatch_signature\tedit_count\tedit_positions\tconsensus_len\tconsensus_reads\tconsensus_frac\tidentity_to_main\tnon_ssr_diffs\tcross_sample_presence\tratio_distribution_flag\tclassification\treason\tsignature_frac\tnon_ssr_identity\tnon_primer_non_ssr_diffs\tpresent_cluster_loci\tmax_ratio\tallelic_band_fraction\ttotal_locus_reads"
    )?;
    for res in results {
        for cl in &res.clusters {
            let fields = [
                run_label.to_string(),
                res.barcode.clone(),
                res.primer.clone(),
                cl.cluster_id.clone(),
                cl.class.to_string(),
                cl.n_reads.to_string(),
                format!("{:.4}", cl.frac_of_locus),
                cl.signature_str.clone(),
                cl.signature.edit_count().to_string(),
                cl.signature.positions_string(),
                cl.consensus_len.to_string(),
                cl.consensus_reads.to_string(),
                format!("{:.4}", cl.consensus_frac),
                format!("{:.4}", cl.identity_to_main),
                cl.non_ssr_diffs.to_string(),
                format!("{:.4}", cl.cross_sample_presence),
                cl.ratio_distribution_flag.clone(),
                cl.classification.as_str().to_string(),
                cl.reason.clone(),
                format!("{:.4}", cl.signature_frac),
                format!("{:.4}", cl.non_ssr_identity),
                cl.non_primer_non_ssr_diffs.to_string(),
                cl.present_cluster_loci.to_string(),
                format!("{:.4}", cl.max_ratio),
                format!("{:.4}", cl.allelic_band_fraction),
                res.total_reads.to_string(),
            ];
            writeln!(
                w,
                "{}",
                fields
                    .iter()
                    .map(|s| tsv_clean(s))
                    .collect::<Vec<_>>()
                    .join("\t")
            )?;
        }
    }
    w.flush()
        .with_context(|| format!("flush {}", path.display()))
}

fn tsv_clean(s: &str) -> String {
    s.replace(['\t', '\n', '\r'], " ")
}

fn write_consensus_fasta(out_dir: &Path, results: &[LocusResult]) -> Result<()> {
    let path = out_dir.join("primer_consensus.fasta");
    let file = File::create(&path).with_context(|| format!("create {}", path.display()))?;
    let mut w = BufWriter::new(file);
    for res in results {
        for cl in &res.clusters {
            if cl.consensus.is_empty() {
                continue;
            }
            writeln!(
                w,
                ">{}__{}__{} class={} classification={} signature={} consensus_len={}",
                res.barcode,
                res.primer,
                cl.cluster_id,
                cl.class,
                cl.classification.as_str(),
                cl.signature_str,
                cl.consensus_len
            )?;
            if let Ok(text) = std::str::from_utf8(&cl.consensus) {
                writeln!(w, "{text}")?;
            }
        }
    }
    w.flush()
        .with_context(|| format!("flush {}", path.display()))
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

fn json_num(v: f64) -> String {
    if v.is_finite() {
        format!("{:.6}", v)
    } else {
        "0.0".to_string()
    }
}

#[allow(clippy::too_many_arguments)]
fn write_qc_json(
    out_dir: &Path,
    run_label: &str,
    params: &PrimerClusterParams,
    results: &[LocusResult],
    counts_by_cls: &HashMap<Classification, u64>,
    clusters_by_cls: &HashMap<Classification, u64>,
    loci_by_primer: &HashMap<String, usize>,
    _loci_with_reads_by_primer: &HashMap<String, usize>,
    ratio_map: &HashMap<(String, String), RatioStats>,
    loci_with_off: u64,
    loci_with_cand: u64,
    loci_with_review: u64,
    loci_with_noise: u64,
    total_reads: u64,
) -> Result<()> {
    let path = out_dir.join("primer_cluster_qc.json");
    let mut out = String::new();
    out.push_str("{\n");
    out.push_str(&format!("  \"run\": \"{}\",\n", json_escape(run_label)));
    out.push_str("  \"feature\": \"primer_cluster_filter\",\n");
    out.push_str("  \"enabled\": true,\n");
    out.push_str("  \"parameters\": {\n");
    out.push_str(&format!(
        "    \"primer_cluster_min_reads\": {},\n",
        params.min_reads
    ));
    out.push_str(&format!(
        "    \"primer_cluster_consensus_frac\": {},\n",
        json_num(params.consensus_frac)
    ));
    out.push_str(&format!(
        "    \"primer_cluster_signature_frac\": {},\n",
        json_num(params.signature_frac)
    ));
    out.push_str(&format!(
        "    \"primer_cluster_paralog_identity\": {},\n",
        json_num(params.paralog_identity)
    ));
    out.push_str(&format!(
        "    \"primer_cluster_allele_identity\": {},\n",
        json_num(params.allele_identity)
    ));
    out.push_str(&format!(
        "    \"primer_cluster_cross_sample_presence\": {},\n",
        json_num(params.cross_sample_presence)
    ));
    out.push_str(&format!(
        "    \"primer_cluster_review_in_genotyping\": {},\n",
        params.review_in_genotyping
    ));
    out.push_str(&format!(
        "    \"consensus_support_identity\": {},\n",
        json_num(CONSENSUS_SUPPORT_IDENTITY)
    ));
    out.push_str(&format!(
        "    \"non_ssr_diff_rate_allowance\": {}\n",
        json_num(NON_SSR_DIFF_RATE_ALLOWANCE)
    ));
    out.push_str("  },\n");

    let get = |m: &HashMap<Classification, u64>, c: Classification| m.get(&c).copied().unwrap_or(0);
    let frac = |v: u64| {
        if total_reads > 0 {
            v as f64 / total_reads as f64
        } else {
            0.0
        }
    };
    let order = [
        Classification::Main,
        Classification::CandidateAllele,
        Classification::ParalogOffTarget,
        Classification::Noise,
        Classification::Review,
    ];
    out.push_str("  \"summary\": {\n");
    out.push_str(&format!("    \"loci_total\": {},\n", results.len()));
    out.push_str(&format!("    \"total_reads\": {},\n", total_reads));
    out.push_str("    \"reads_by_classification\": {");
    for (i, c) in order.iter().enumerate() {
        if i > 0 {
            out.push_str(", ");
        }
        out.push_str(&format!("\"{}\": {}", c.as_str(), get(counts_by_cls, *c)));
    }
    out.push_str("},\n");
    out.push_str("    \"clusters_by_classification\": {");
    for (i, c) in order.iter().enumerate() {
        if i > 0 {
            out.push_str(", ");
        }
        out.push_str(&format!("\"{}\": {}", c.as_str(), get(clusters_by_cls, *c)));
    }
    out.push_str("},\n");
    let cand = get(counts_by_cls, Classification::CandidateAllele);
    let off = get(counts_by_cls, Classification::ParalogOffTarget);
    let noise = get(counts_by_cls, Classification::Noise);
    let review = get(counts_by_cls, Classification::Review);
    out.push_str(&format!(
        "    \"candidate_reads\": {}, \"candidate_frac\": {},\n",
        cand,
        json_num(frac(cand))
    ));
    out.push_str(&format!(
        "    \"offtarget_reads\": {}, \"offtarget_frac\": {},\n",
        off,
        json_num(frac(off))
    ));
    out.push_str(&format!(
        "    \"noise_reads\": {}, \"noise_frac\": {},\n",
        noise,
        json_num(frac(noise))
    ));
    out.push_str(&format!(
        "    \"review_reads\": {}, \"review_frac\": {},\n",
        review,
        json_num(frac(review))
    ));
    out.push_str(&format!(
        "    \"loci_with_offtarget\": {}, \"loci_with_candidate\": {}, \"loci_with_review\": {}, \"loci_with_noise\": {}\n",
        loci_with_off, loci_with_cand, loci_with_review, loci_with_noise
    ));
    out.push_str("  },\n");

    // Per-primer summary.
    out.push_str("  \"per_primer\": {\n");
    let mut primer_names: Vec<String> = results
        .iter()
        .map(|r| r.primer.clone())
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    primer_names.sort();
    for (pi, primer) in primer_names.iter().enumerate() {
        let mut p_total = 0u64;
        let mut p_off = 0u64;
        let mut p_noise = 0u64;
        let mut p_cand = 0u64;
        let mut p_review = 0u64;
        let mut p_main = 0u64;
        for res in results.iter().filter(|r| &r.primer == primer) {
            p_total += res.total_reads;
            for cl in &res.clusters {
                match cl.classification {
                    Classification::Main => p_main += cl.n_reads,
                    Classification::Noise => p_noise += cl.n_reads,
                    Classification::ParalogOffTarget => p_off += cl.n_reads,
                    Classification::CandidateAllele => p_cand += cl.n_reads,
                    Classification::Review => p_review += cl.n_reads,
                }
            }
        }
        let loci = loci_by_primer.get(primer).copied().unwrap_or(0);
        out.push_str(&format!(
            "    \"{}\": {{\"loci_with_reads\": {}, \"total_reads\": {}, \"main_reads\": {}, \"candidate_reads\": {}, \"offtarget_reads\": {}, \"noise_reads\": {}, \"review_reads\": {}}}{}\n",
            json_escape(primer),
            loci,
            p_total,
            p_main,
            p_cand,
            p_off,
            p_noise,
            p_review,
            if pi + 1 == primer_names.len() { "" } else { "," }
        ));
    }
    out.push_str("  },\n");

    // Affected loci (off-target / candidate / review clusters).
    out.push_str("  \"affected_loci\": [");
    let mut first_locus = true;
    for res in results {
        let any_affecting = res.clusters.iter().any(|c| {
            matches!(
                c.classification,
                Classification::ParalogOffTarget
                    | Classification::CandidateAllele
                    | Classification::Review
            )
        });
        if !any_affecting {
            continue;
        }
        if !first_locus {
            out.push(',');
        }
        first_locus = false;
        out.push_str("\n    {");
        out.push_str(&format!(
            "\"sample\": \"{}\", \"primer\": \"{}\", \"total_reads\": {}, \"filtered_reads\": {}",
            json_escape(&res.barcode),
            json_escape(&res.primer),
            res.total_reads,
            res.clusters
                .iter()
                .filter(|c| c.classification.is_kept(params.review_in_genotyping))
                .map(|c| c.n_reads)
                .sum::<u64>()
        ));
        let sum_cls = |cls: Classification| -> u64 {
            res.clusters
                .iter()
                .filter(|c| c.classification == cls)
                .map(|c| c.n_reads)
                .sum()
        };
        out.push_str(&format!(
            ", \"offtarget_reads\": {}, \"noise_reads\": {}, \"candidate_reads\": {}, \"review_reads\": {}",
            sum_cls(Classification::ParalogOffTarget),
            sum_cls(Classification::Noise),
            sum_cls(Classification::CandidateAllele),
            sum_cls(Classification::Review)
        ));
        out.push_str(", \"clusters\": [");
        let mut first_cl = true;
        for cl in res.clusters.iter().filter(|c| {
            c.classification != Classification::Main
                && (c.classification != Classification::Noise
                    || c.n_reads >= params.min_reads as u64)
        }) {
            if !first_cl {
                out.push(',');
            }
            first_cl = false;
            out.push_str(&format!(
                "{{\"cluster_id\": \"{}\", \"signature\": \"{}\", \"classification\": \"{}\", \"n_reads\": {}, \"frac_of_locus\": {}, \"consensus_len\": {}, \"identity_to_main\": {}, \"non_ssr_identity\": {}, \"cross_sample_presence\": {}, \"ratio_distribution_flag\": \"{}\", \"reason\": \"{}\"}}",
                json_escape(&cl.cluster_id),
                json_escape(&cl.signature_str),
                cl.classification.as_str(),
                cl.n_reads,
                json_num(cl.frac_of_locus),
                cl.consensus_len,
                json_num(cl.identity_to_main),
                json_num(cl.non_ssr_identity),
                json_num(cl.cross_sample_presence),
                json_escape(&cl.ratio_distribution_flag),
                json_escape(&cl.reason)
            ));
        }
        out.push_str("]}");
    }
    if !first_locus {
        out.push_str("\n  ");
    }
    out.push_str("],\n");

    // Cross-sample signature ratio table (useful for report / calibration).
    out.push_str("  \"signature_stats\": [");
    let mut keys: Vec<&(String, String)> = ratio_map.keys().collect();
    keys.sort();
    for (i, key) in keys.iter().enumerate() {
        let st = &ratio_map[*key];
        if i > 0 {
            out.push(',');
        }
        out.push_str(&format!(
            "\n    {{\"primer\": \"{}\", \"signature\": \"{}\", \"cross_sample_presence\": {}, \"present_cluster_loci\": {}, \"allelic_band_fraction\": {}, \"ratio_distribution_flag\": \"{}\", \"min_ratio\": {}, \"median_ratio\": {}, \"max_ratio\": {}}}",
            json_escape(&key.0),
            json_escape(&key.1),
            json_num(st.cross_sample_presence),
            st.present_cluster_loci,
            json_num(st.allelic_band_fraction),
            json_escape(&st.ratio_flag),
            json_num(st.min_ratio),
            json_num(st.median_ratio),
            json_num(st.max_ratio)
        ));
    }
    if !keys.is_empty() {
        out.push_str("\n  ");
    }
    out.push_str("]\n}\n");

    fs::write(&path, out).with_context(|| format!("write {}", path.display()))
}

// ---------------------------------------------------------------------------
// Unit tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn pr(fwd: &str, rev: &str) -> PrimerSeqs {
        let f: Vec<u8> = fwd.as_bytes().to_vec();
        let r: Vec<u8> = rev.as_bytes().to_vec();
        let rc_rev = reverse_complement(&r);
        PrimerSeqs {
            fwd_len: f.len(),
            rev_len: r.len(),
            fwd: f,
            rc_rev,
        }
    }

    fn rc(seq: &str) -> String {
        String::from_utf8(reverse_complement(seq.as_bytes())).unwrap()
    }

    #[test]
    fn signature_exact_and_roundtrip() {
        let p = pr("ACGTACGTACGTACGTACGT", "TTGCAAGCTTGCAAGCTTGC");
        let read = format!(
            "{}GATTACA{}",
            "ACGTACGTACGTACGTACGT",
            rc("TTGCAAGCTTGCAAGCTTGC")
        );
        let sig = signature_for_read(read.as_bytes(), &p);
        assert!(sig.is_exact());
        assert_eq!(sig.canonical(), "F:exact;R:exact");
        let parsed = PrimerSignature::parse(&sig.canonical()).unwrap();
        assert_eq!(parsed, sig);
    }

    #[test]
    fn signature_three_prime_forward_mismatch() {
        let fwd = "CCGGCAGTCGATTACTCCACG";
        let rev = "CAGTAGCCCCTCAAGCAAAACATTC";
        let p = pr(fwd, rev);
        let mut f_mut: Vec<u8> = fwd.as_bytes().to_vec();
        f_mut[20] = b'T'; // last base G -> T
        let read = format!(
            "{}{}{}",
            String::from_utf8(f_mut).unwrap(),
            "ACGTTGCAACGTTGCAACG",
            rc(rev)
        );
        let sig = signature_for_read(read.as_bytes(), &p);
        assert_eq!(sig.canonical(), "F:sub@21:G>T(3p);R:exact");
        assert_eq!(sig.edit_count(), 1);
        assert!(sig.f_edits[0].three_prime);
        assert_eq!(PrimerSignature::parse(&sig.canonical()).unwrap(), sig);
    }

    #[test]
    fn signature_reverse_primer_positions_and_complements() {
        let fwd = "ACGTACGTACGTACGTACGT";
        let rev = "TTGCAAGCTTGCAAGCTTGC";
        let p = pr(fwd, rev);
        let rcr = rc(rev);
        let insert = "GATTACAGATTACAGATTACA";
        let read = format!("{fwd}{insert}{rcr}");
        // Mutate R primer position 3 (0-based index 2 = G) -> T.
        let q = rev.len() - 3;
        let pos = read.len() - rcr.len() + q;
        let mut bytes = read.into_bytes();
        bytes[pos] = b'A'; // complement of read base A on R strand is T; rcR base is C -> A
        let sig = signature_for_read(&bytes, &p);
        assert_eq!(sig.canonical(), "F:exact;R:sub@3:G>T");
        assert_eq!(sig.r_edits[0].from, Some(b'G'));
        assert_eq!(sig.r_edits[0].to, Some(b'T'));
    }

    #[test]
    fn signature_indels_and_positions_string() {
        let fwd = "ACGTACGTACGTACGTACGT";
        let rev = "TTGCAAGCTTGCAAGCTTGC";
        let p = pr(fwd, rev);
        let insert = "GATTACAGATTACAGATTACA";
        let read = format!("{fwd}{insert}{}", rc(rev));
        // Delete F position 5.
        let mut bytes = read.clone().into_bytes();
        bytes.remove(4);
        let sig = signature_for_read(&bytes, &p);
        assert!(sig.canonical().starts_with("F:del@5:A"));
        assert_eq!(sig.positions_string(), "F:del:5:A;R:exact");
        // Insert a T after F position 5.
        let mut bytes = read.clone().into_bytes();
        bytes.insert(5, b'T');
        let sig = signature_for_read(&bytes, &p);
        assert!(sig.canonical().starts_with("F:ins@5:T"));
    }

    #[test]
    fn consensus_with_errors_and_indels() {
        let base = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let mut seqs = vec![base.to_vec()];
        let mut counts = vec![80u64];
        // 10 reads with single substitutions at different positions
        for i in 0..10 {
            let mut s = base.to_vec();
            let idx = 2 + i;
            s[idx] = if s[idx] == b'A' { b'C' } else { b'A' };
            seqs.push(s);
            counts.push(1);
        }
        // 5 reads with a single-base deletion at a non-critical position
        for _ in 0..5 {
            let mut s = base.to_vec();
            s.remove(20);
            seqs.push(s);
            counts.push(1);
        }
        let cons = build_consensus(&seqs, &counts);
        assert_eq!(cons.consensus, base.to_vec());
        assert_eq!(cons.consensus_reads, 95);
        assert!((cons.consensus_frac - 1.0).abs() < 1e-12);
    }

    #[test]
    fn consensus_majority_over_spread_errors() {
        // No single exact sequence is a majority, but column-wise majority
        // recovers the true sequence.
        let base = b"ACGTACGTACGTACGTACGT";
        let mut seqs = Vec::new();
        let mut counts = Vec::new();
        for i in 0..10 {
            let mut s = base.to_vec();
            let idx = (i * 2) % base.len();
            s[idx] = if s[idx] == b'A' { b'C' } else { b'A' };
            seqs.push(s);
            counts.push(1);
        }
        let cons = build_consensus(&seqs, &counts);
        assert_eq!(cons.consensus, base.to_vec());
        assert_eq!(cons.consensus_reads, 10);
    }

    fn rs(presence: f64, band_frac: f64, flag: &str, loci: usize) -> RatioStats {
        RatioStats {
            cross_sample_presence: presence,
            present_cluster_loci: loci,
            allelic_band_fraction: band_frac,
            ratio_flag: flag.to_string(),
            max_ratio: band_frac,
            min_ratio: 0.05,
            median_ratio: 0.1,
        }
    }

    #[test]
    fn classification_noise_branches() {
        let p = PrimerClusterParams::default();
        let st = rs(0.5, 0.0, "continuous", 2);
        let (c, r) = classify_cluster(false, 9, 1.0, 1.0, 0.99, 0.99, 0, 0, 200, &st, &p);
        assert_eq!(c, Classification::Noise, "{r}");
        let (c, r) = classify_cluster(false, 20, 0.79, 1.0, 0.99, 0.99, 0, 0, 200, &st, &p);
        assert_eq!(c, Classification::Noise, "{r}");
        let (c, r) = classify_cluster(false, 20, 0.9, 0.79, 0.99, 0.99, 0, 0, 200, &st, &p);
        assert_eq!(c, Classification::Noise, "{r}");
    }

    #[test]
    fn classification_paralog_by_divergence_and_presence() {
        let p = PrimerClusterParams::default();
        // Divergent identity.
        let st = rs(0.1, 0.0, "none", 0);
        let (c, r) = classify_cluster(false, 45, 1.0, 1.0, 0.67, 0.65, 80, 60, 200, &st, &p);
        assert_eq!(c, Classification::ParalogOffTarget, "{r}");
        // High presence + continuous ratios, homologous sequence.
        let st = rs(1.0, 0.0, "continuous", 23);
        let (c, r) = classify_cluster(false, 45, 1.0, 1.0, 0.90, 0.99, 1, 0, 200, &st, &p);
        assert_eq!(c, Classification::ParalogOffTarget, "{r}");
        // Non-SSR significant difference.
        let st = rs(0.3, 0.7, "allelic_segregation", 3);
        let (c, r) = classify_cluster(false, 100, 1.0, 1.0, 0.96, 0.96, 6, 5, 200, &st, &p);
        assert_eq!(c, Classification::ParalogOffTarget, "{r}");
        // Continuous fluctuation across >=2 samples.
        let st = rs(0.39, 0.0, "continuous", 9);
        let (c, r) = classify_cluster(false, 20, 1.0, 1.0, 0.97, 0.98, 4, 3, 200, &st, &p);
        assert_eq!(c, Classification::ParalogOffTarget, "{r}");
    }

    #[test]
    fn classification_candidate_and_review() {
        let p = PrimerClusterParams::default();
        // Homologous, only primer-site difference, allelic segregation.
        let st = rs(0.22, 1.0, "allelic_segregation", 4);
        let (c, r) = classify_cluster(false, 120, 1.0, 1.0, 1.0, 0.996, 1, 0, 200, &st, &p);
        assert_eq!(c, Classification::CandidateAllele, "{r}");
        // Homologous, single flank SNP allowed, SSR-driven length difference.
        let st = rs(0.26, 0.67, "allelic_segregation", 3);
        let (c, r) = classify_cluster(false, 20, 1.0, 1.0, 0.88, 0.98, 2, 1, 90, &st, &p);
        assert_eq!(c, Classification::CandidateAllele, "{r}");
        // Homologous but no allelic evidence and low presence -> review.
        let st = rs(0.1, 0.0, "none", 0);
        let (c, r) = classify_cluster(false, 20, 1.0, 1.0, 0.99, 0.99, 1, 0, 200, &st, &p);
        assert_eq!(c, Classification::Review, "{r}");
    }

    #[test]
    fn compare_to_main_masks_ssr_indels() {
        // 4bp SSR differs in length, outside sequence identical.
        let main = b"AAAAACACACACACACGGGGTTTTCCCCGGGG";
        let cluster = b"AAAAACACACACACACACACGGGGTTTTCCCCGGGG";
        // SSR starts at 5..=19 in main (7 AC units) and 5..=23 in cluster (9 units)
        let f = compare_to_main(main, cluster, &[(5, 19)], &[(5, 23)], 4, 4);
        assert_eq!(f.non_ssr_diffs, 0, "{f:?}");
        assert_eq!(f.non_primer_non_ssr_diffs, 0);
        assert!((f.non_ssr_identity - 1.0).abs() < 1e-12);
        assert!(f.identity_to_main < 1.0);
    }

    #[test]
    fn compare_to_main_counts_flank_and_primer_diffs() {
        let main = b"ACGTACGTACGTACGTACGTGGGGTTTTCCCCGGGG";
        let mut clust = main.to_vec();
        clust[2] = b'A'; // primer zone
        clust[20] = b'A'; // flank
        let f = compare_to_main(main, &clust, &[], &[], 4, 4);
        assert_eq!(f.non_ssr_diffs, 2);
        assert_eq!(f.non_primer_non_ssr_diffs, 1, "{f:?}");
    }

    #[test]
    fn ratio_flag_segmentation() {
        let acc = SigAccum {
            any_loci: 9,
            cluster_loci: 3,
            ratios: vec![0.05, 0.48, 0.51],
        };
        let st = finalize_ratio_stats(&acc, 10);
        assert!((st.cross_sample_presence - 0.9).abs() < 1e-12);
        assert_eq!(st.ratio_flag, "allelic_segregation");
        assert!((st.allelic_band_fraction - 2.0 / 3.0).abs() < 1e-12);

        let acc = SigAccum {
            any_loci: 22,
            cluster_loci: 22,
            ratios: vec![0.02, 0.10, 0.20, 0.35],
        };
        let st = finalize_ratio_stats(&acc, 23);
        assert_eq!(st.ratio_flag, "continuous");
        assert!((st.cross_sample_presence - 22.0 / 23.0).abs() < 1e-12);
    }

    #[test]
    fn output_dir_force_semantics() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path().join("pc");
        prepare_output_dir(&dir, false).unwrap();
        assert!(dir.join("filtered").is_dir());
        fs::write(dir.join("primer_clusters.tsv"), b"old").unwrap();
        fs::write(dir.join("keep.txt"), b"keep").unwrap();
        assert!(validate_output_dir(&dir, false).is_err());
        prepare_output_dir(&dir, true).unwrap();
        assert!(!dir.join("primer_clusters.tsv").exists());
        assert!(dir.join("keep.txt").exists());

        let not_dir = tmp.path().join("file");
        fs::write(&not_dir, b"x").unwrap();
        assert!(validate_output_dir(&not_dir, true).is_err());
    }
}
