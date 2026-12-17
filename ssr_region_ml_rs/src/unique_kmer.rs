//! Cross-allele flank precision utilities: longest common prefix/suffix,
//! boundary allele-specific groups, and minimal unique boundary k-mers.
//!
//! Pure functions with no shared state across amplicons.  Unique substring
//! occurrence counting uses a suffix automaton built in O(L) with propagated
//! end-position counts; results are identical to brute-force overlapping
//! substring counting.

use std::collections::BTreeSet;

/// Side of an SSR region boundary.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KmerSide {
    Left,
    Right,
}

/// Longest common prefix length (bytes) across a non-empty set of strings.
pub fn lcp_len(strings: &[&str]) -> usize {
    if strings.is_empty() {
        return 0;
    }
    let min_len = strings.iter().map(|s| s.len()).min().unwrap_or(0);
    let first = strings[0].as_bytes();
    let mut k = 0;
    while k < min_len && strings[1..].iter().all(|s| s.as_bytes()[k] == first[k]) {
        k += 1;
    }
    k
}

/// Longest common suffix length (bytes) across a non-empty set of strings.
pub fn lcs_len(strings: &[&str]) -> usize {
    if strings.is_empty() {
        return 0;
    }
    let min_len = strings.iter().map(|s| s.len()).min().unwrap_or(0);
    let first = strings[0].as_bytes();
    let mut k = 0;
    while k < min_len
        && strings[1..]
            .iter()
            .all(|s| s.as_bytes()[s.len() - 1 - k] == first[first.len() - 1 - k])
    {
        k += 1;
    }
    k
}

/// Number of distinct boundary groups formed by `(left_adjacent, right_adjacent)`
/// pairs, where each side is truncated to `window` bases adjacent to the region.
pub fn distinct_boundary_groups(
    left_flanks: &[&str],
    right_flanks: &[&str],
    window: usize,
) -> usize {
    let mut groups: BTreeSet<(&str, &str)> = BTreeSet::new();
    for (lf, rf) in left_flanks.iter().zip(right_flanks.iter()) {
        let lstart = lf.len().saturating_sub(window);
        let left_adj = &lf[lstart..];
        let right_adj = &rf[..rf.len().min(window)];
        groups.insert((left_adj, right_adj));
    }
    groups.len()
}

/// A suffix automaton over bytes with end-position occurrence counts.
#[derive(Clone, Debug)]
pub struct SuffixAutomaton {
    next: Vec<Vec<(u8, usize)>>,
    occ: Vec<u64>,
}

impl SuffixAutomaton {
    pub fn new(seq: &str) -> Self {
        let mut next: Vec<Vec<(u8, usize)>> = vec![Vec::new()];
        let mut link: Vec<isize> = vec![-1];
        let mut len: Vec<usize> = vec![0];
        let mut occ: Vec<u64> = vec![0];
        let mut last = 0usize;
        for &b in seq.as_bytes() {
            let cur = next.len();
            next.push(Vec::new());
            link.push(0);
            len.push(len[last] + 1);
            occ.push(1);
            let mut p = last as isize;
            while p >= 0 && !has_edge(&next[p as usize], b) {
                set_edge(&mut next[p as usize], b, cur);
                p = link[p as usize];
            }
            if p < 0 {
                link[cur] = 0;
            } else {
                let q = get_edge(&next[p as usize], b).expect("edge exists");
                if len[p as usize] + 1 == len[q] {
                    link[cur] = q as isize;
                } else {
                    let clone = next.len();
                    next.push(next[q].clone());
                    link.push(link[q]);
                    len.push(len[p as usize] + 1);
                    occ.push(0);
                    while p >= 0 && get_edge(&next[p as usize], b) == Some(q) {
                        set_edge(&mut next[p as usize], b, clone);
                        p = link[p as usize];
                    }
                    link[q] = clone as isize;
                    link[cur] = clone as isize;
                }
            }
            last = cur;
        }
        let mut order: Vec<usize> = (0..next.len()).collect();
        order.sort_by(|&a, &b| len[b].cmp(&len[a]).then_with(|| a.cmp(&b)));
        for &v in &order {
            if link[v] >= 0 {
                let p = link[v] as usize;
                occ[p] += occ[v];
            }
        }
        Self { next, occ }
    }

    /// Number of (overlapping) occurrences of `pat` in the indexed sequence.
    pub fn count_occ(&self, pat: &str) -> usize {
        if pat.is_empty() {
            return 0;
        }
        let mut state = 0usize;
        for &b in pat.as_bytes() {
            match get_edge(&self.next[state], b) {
                Some(nx) => state = nx,
                None => return 0,
            }
        }
        self.occ[state] as usize
    }
}

fn get_edge(edges: &[(u8, usize)], b: u8) -> Option<usize> {
    edges.iter().find(|&&(c, _)| c == b).map(|&(_, to)| to)
}

fn has_edge(edges: &[(u8, usize)], b: u8) -> bool {
    edges.iter().any(|&(c, _)| c == b)
}

fn set_edge(edges: &mut Vec<(u8, usize)>, b: u8, to: usize) {
    if let Some(slot) = edges.iter_mut().find(|&&mut (c, _)| c == b) {
        slot.1 = to;
    } else {
        edges.push((b, to));
    }
}

/// Brute-force overlapping occurrence count (reference for tests and small
/// queries).
pub fn count_occ_bruteforce(seq: &str, pat: &str) -> usize {
    if pat.is_empty() || pat.len() > seq.len() {
        return 0;
    }
    let sb = seq.as_bytes();
    let pb = pat.as_bytes();
    let mut n = 0usize;
    let mut i = 0usize;
    while i + pb.len() <= sb.len() {
        if &sb[i..i + pb.len()] == pb {
            n += 1;
            i += 1;
        } else {
            i += 1;
        }
    }
    n
}

/// Minimal unique boundary k-mer anchored at `boundary` in `seq`.
///
/// Left side searches suffixes ending at `boundary` (`seq[boundary-k..boundary]`);
/// right side searches prefixes starting at `boundary` (`seq[boundary..boundary+k]`).
/// Returns `(k, kmer)` for the smallest `k` in `[min_k, max(max_k, avail)]`
/// that occurs exactly once in `seq`.
pub fn minimal_unique_kmer(
    seq: &str,
    boundary: usize,
    side: KmerSide,
    min_k: usize,
    max_k: usize,
) -> Option<(usize, String)> {
    if boundary > seq.len() || min_k == 0 {
        return None;
    }
    let sam = SuffixAutomaton::new(seq);
    let avail = match side {
        KmerSide::Left => boundary,
        KmerSide::Right => seq.len() - boundary,
    };
    for k in min_k..=max_k.min(avail) {
        let km = match side {
            KmerSide::Left => &seq[boundary - k..boundary],
            KmerSide::Right => &seq[boundary..boundary + k],
        };
        if sam.count_occ(km) == 1 {
            return Some((k, km.to_string()));
        }
    }
    None
}

/// Read-level anchor quality for a boundary k-mer: `(hit_frac, unique_frac)`
/// where `hit_frac` is the fraction of reads with at least one exact
/// occurrence and `unique_frac` the fraction with exactly one occurrence.
pub fn kmer_read_stats(seqs: &[String], kmer: &str) -> (f64, f64) {
    if seqs.is_empty() || kmer.is_empty() {
        return (0.0, 0.0);
    }
    let mut hit = 0usize;
    let mut unique = 0usize;
    for s in seqs {
        let c = count_occ_bruteforce(s, kmer);
        if c >= 1 {
            hit += 1;
        }
        if c == 1 {
            unique += 1;
        }
    }
    let n = seqs.len() as f64;
    (hit as f64 / n, unique as f64 / n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lcp_lcs_match_bruteforce() {
        assert_eq!(lcp_len(&["ACGTAC", "ACGTAA", "ACGTAG"]), 5);
        assert_eq!(lcs_len(&["GGGGACGT", "TTTTACGT", "ACGT"]), 4);
        assert_eq!(lcp_len(&[]), 0);
        assert_eq!(lcs_len(&["AC", "GT"]), 0);
        assert_eq!(lcp_len(&[""]), 0);
    }

    #[test]
    fn boundary_groups_detect_allele_specific_boundaries() {
        // Identical 10bp adjacent flanks on both sides -> one group.
        assert_eq!(
            distinct_boundary_groups(
                &["AAAACGTACG", "TTTTCGTACG"],
                &["GGGGTTTTAA", "GGGGTTTTAA"],
                10
            ),
            2
        );
        assert_eq!(
            distinct_boundary_groups(
                &["AAAACGTACG", "AAAACGTACG"],
                &["GGGGTTTTAA", "GGGGTTTTAA"],
                10
            ),
            1
        );
        // Left adjacent differs only beyond the window -> one group.
        assert_eq!(
            distinct_boundary_groups(
                &["AAAAACGTACG", "TTTTACGTACG"],
                &["GGGGTTTTAA", "GGGGTTTTAA"],
                10
            ),
            2
        );
        // Right adjacent differs -> two groups.
        assert_eq!(
            distinct_boundary_groups(
                &["AAAACGTACG", "AAAACGTACG"],
                &["GGGGTTTTAA", "GGGGTTTTAC"],
                10
            ),
            2
        );
    }

    #[test]
    fn suffix_automaton_matches_bruteforce_occurrences() {
        let seqs = [
            "ACACACACACGTACGTACAC",
            "AAAAAAAAAAA",
            "ATCGATCGATCGATCG",
        ];
        for seq in seqs {
            let sam = SuffixAutomaton::new(seq);
            for k in 1..=seq.len().min(8) {
                for i in 0..=seq.len() - k {
                    let pat = &seq[i..i + k];
                    assert_eq!(
                        sam.count_occ(pat),
                        count_occ_bruteforce(seq, pat),
                        "seq={seq} pat={pat}"
                    );
                }
            }
        }
    }

    #[test]
    fn minimal_unique_kmer_matches_bruteforce() {
        let region = "ACGACGACGACG";
        let seq = format!("TTTTGGGG{region}CCCCTTTT");
        let boundary = 8usize;
        let end = boundary + region.len();
        for side in [KmerSide::Left, KmerSide::Right] {
            let b = match side {
                KmerSide::Left => boundary,
                KmerSide::Right => end,
            };
            let got = minimal_unique_kmer(&seq, b, side, 1, 25);
            let avail = match side {
                KmerSide::Left => b,
                KmerSide::Right => seq.len() - b,
            };
            let mut expected = None;
            for k in 1..=avail.min(25) {
                let km = match side {
                    KmerSide::Left => &seq[b - k..b],
                    KmerSide::Right => &seq[b..b + k],
                };
                if count_occ_bruteforce(&seq, km) == 1 {
                    expected = Some((k, km.to_string()));
                    break;
                }
            }
            assert_eq!(got, expected, "side={side:?}");
            assert!(got.is_some(), "side={side:?}");
        }
    }

    #[test]
    fn kmer_read_stats_are_fractions() {
        let reads = vec![
            "AAAACGTAC".to_string(),
            "TTTTCGTAC".to_string(),
            "GGGGCGTAC".to_string(),
            "GGGGGGGGG".to_string(),
        ];
        let (hit, uniq) = kmer_read_stats(&reads, "CGTAC");
        assert!((hit - 0.75).abs() < 1e-12);
        assert!((uniq - 0.75).abs() < 1e-12);
        assert_eq!(kmer_read_stats(&reads, ""), (0.0, 0.0));
    }
}
