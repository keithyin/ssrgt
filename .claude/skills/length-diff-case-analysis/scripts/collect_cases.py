#!/usr/bin/env python3
"""Collect length-inconsistent loci from a two-run ssrgt consistency directory.

Usage:
  python3 collect_cases.py --result-dir runs/<dir> --out runs/<dir>/length_diff_cases.json
"""
import argparse
import csv
import datetime as dt
import glob
import json
import os
import re
import sys
from collections import OrderedDict


def find_runs(fieldnames):
    labels = []
    for col in fieldnames:
        m = re.match(r"^gt_(.+)$", col)
        if m and m.group(1) not in labels:
            labels.append(m.group(1))
    return labels


def find_file_for_run(result_dir, label, pattern_templates):
    candidates = []
    for tpl in pattern_templates:
        candidates += glob.glob(os.path.join(result_dir, tpl.format(label=label)))
    candidates = [p for p in candidates if os.path.isfile(p)]
    if candidates:
        return sorted(candidates)[0]
    # fallback: any matching file whose relative path contains the label
    hits = []
    for pat in pattern_templates:
        generic = pat.format(label="*")
        for p in glob.glob(os.path.join(result_dir, generic)):
            if os.path.isfile(p) and label in os.path.relpath(p, result_dir):
                hits.append(p)
    return sorted(hits)[0] if hits else None


def find_calls(result_dir, label):
    direct = [
        f"run_{label}/calls.tsv",
        f"{label}/calls.tsv",
        f"calls_{label}.tsv",
    ]
    p = find_file_for_run(result_dir, label, direct)
    if p:
        return p
    for p in glob.glob(os.path.join(result_dir, "**", "calls.tsv"), recursive=True):
        if label in os.path.relpath(p, result_dir):
            return p
    return None


def find_diagnostics(result_dir, label):
    direct = [
        f"diagnostics_{label}.jsonl",
        f"diagnostics_{label}*.jsonl",
        f"*{label}*diagnostics*.jsonl",
    ]
    p = find_file_for_run(result_dir, label, direct)
    if p:
        return p
    for p in glob.glob(os.path.join(result_dir, "*.jsonl")):
        if "diagnostics" in os.path.basename(p).lower() and label in os.path.basename(p):
            return p
    return None


def load_calls(path):
    if not path:
        return {}
    table = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            table[(row.get("sample", ""), row.get("primer", ""))] = row
    return table


def parse_region_summary(text):
    """Return list of region dicts parsed from region_summary."""
    if not text:
        return []
    parts = [p for p in text.split(";") if p.strip()]
    if len(parts) == 1 and parts[0].startswith("NO_SSR"):
        return [{"idx": None, "raw": parts[0], "special": True}]
    out = []
    for part in parts:
        m = re.match(r"^(R\d+):([^:]+):(het|hom|no_call):unit=(.*)$", part.strip())
        if m:
            out.append({
                "idx": int(m.group(1)[1:]),
                "alleles": m.group(2),
                "zygosity": m.group(3),
                "unit": m.group(4),
                "raw": part,
            })
        else:
            out.append({"idx": None, "raw": part, "special": True})
    return out


def dist_top(counts, n=15):
    """Top length -> count entries, sorted by length numeric."""
    items = []
    for k, v in (counts or {}).items():
        try:
            items.append([int(k), int(v)])
        except (TypeError, ValueError):
            continue
    items.sort(key=lambda x: x[0])
    return items


def peak_items(counts, n=8):
    items = dist_top(counts)
    items.sort(key=lambda x: (-x[1], x[0]))
    return items[:n]


def total(dist):
    return sum(v for _, v in dist)


def load_diagnostics(path, wanted_keys):
    """Stream diagnostics jsonl, keep only wanted (barcode, primer)."""
    table = {}
    if not path or not os.path.exists(path):
        return table
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            key = (rec.get("barcode", ""), rec.get("primer", ""))
            if key in wanted_keys:
                table[key] = rec
    return table


def region_map_from_diag(rec):
    if not rec:
        return {}
    out = {}
    for r in rec.get("regions", []):
        out[r.get("idx")] = r
    return out



def _read_fasta(path):
    seqs = {}
    name = None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def find_reference_fasta(result_dir, explicit=None):
    if explicit and os.path.exists(explicit):
        return explicit
    run_sh = os.path.join(result_dir, "run.sh")
    if os.path.exists(run_sh):
        txt = open(run_sh, encoding="utf-8", errors="ignore").read()
        m = re.search(r"--reference-fasta\s+([^\s\"']+)", txt)
        if m and os.path.exists(m.group(1)):
            return m.group(1)
    for cand in (
        "/data1/ccs_data/2026Q4-tianchengweilai/corn-amplicon-seq.renamed.fasta",
    ):
        if os.path.exists(cand):
            return cand
    return None


def pick_reference_sequence(fasta_dict, primer):
    if not fasta_dict:
        return None, None
    if primer in fasta_dict:
        return primer, fasta_dict[primer]
    hits = [k for k in fasta_dict if primer in k or k in primer]
    if hits:
        k = sorted(hits)[0]
        return k, fasta_dict[k]
    return None, None


def find_amplicut_fastq(result_dir, label, barcode, primer):
    base = f"{barcode}__{primer}.fastq"
    direct = [
        os.path.join(result_dir, f"run_{label}", "amplicut", base),
        os.path.join(result_dir, label, "amplicut", base),
        os.path.join(result_dir, f"run_{label}", "primer_cluster", "filtered", base),
    ]
    for p in direct:
        if os.path.isfile(p):
            return p
    pat = os.path.join(result_dir, "**", base)
    hits = sorted(glob.glob(pat, recursive=True))
    return hits[0] if hits else None


def load_fastq_seqs(path):
    seqs = []
    if not path or not os.path.exists(path):
        return seqs
    with open(path, encoding="utf-8", errors="ignore") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip().upper()
            fh.readline()
            fh.readline()
            if seq:
                seqs.append(seq)
    return seqs


def top_sequence_classes(seqs, max_classes=4):
    counts = {}
    for s in seqs:
        counts[s] = counts.get(s, 0) + 1
    total = len(seqs) or 1
    items = sorted(counts.items(), key=lambda kv: (-kv[1], len(kv[0]), kv[0]))
    out = []
    for seq, cnt in items[:max_classes]:
        pct = cnt / total
        # keep the top 2 classes always; skip tiny single-read error classes
        if len(out) >= 2 and pct < 0.01:
            continue
        out.append({
            "seq": seq,
            "len": len(seq),
            "count": cnt,
            "pct": round(pct, 4),
        })
    return out, len(seqs)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--result-dir", required=True)
    ap.add_argument("--consistency", default=None,
                    help="default: <result-dir>/consistency_all_loci.tsv")
    ap.add_argument("--out", default=None)
    ap.add_argument("--reference-fasta", default=None,
                    help="reference FASTA used by ssrgt (default: auto-detect from run.sh)")
    args = ap.parse_args()

    result_dir = os.path.abspath(args.result_dir)
    consistency = args.consistency or os.path.join(result_dir, "consistency_all_loci.tsv")
    ref_fasta_path = find_reference_fasta(result_dir, args.reference_fasta)
    ref_fasta = _read_fasta(ref_fasta_path) if ref_fasta_path else {}
    if not os.path.exists(consistency):
        sys.exit(f"找不到一致性比较表: {consistency}")

    with open(consistency, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = reader.fieldnames or []
        rows = list(reader)

    runs = find_runs(fieldnames)
    if not runs:
        sys.exit("无法从表头找到 gt_<run> 列，请确认这是 consistency_all_loci.tsv")

    # Build case candidates
    bad_rows = []
    for row in rows:
        length_bad = row.get("length_consistent") == "no"
        if not length_bad and row.get("length_consistent") in (None, ""):
            # fallback: compare gt columns
            gts = [row.get(f"gt_{r}", "") for r in runs]
            length_bad = len(set(gts)) > 1
        if length_bad:
            bad_rows.append(row)

    wanted = set()
    for row in bad_rows:
        for r in runs:
            bc = row.get(f"bc_{r}")
            if bc:
                wanted.add((bc, row.get("primer", "")))

    calls_by_run = {}
    diag_by_run = {}
    diag_paths = {}
    for r in runs:
        calls_path = find_calls(result_dir, r)
        calls_by_run[r] = load_calls(calls_path)
        dpath = find_diagnostics(result_dir, r)
        diag_paths[r] = dpath
        diag_by_run[r] = load_diagnostics(dpath, wanted)

    cases = []
    terms = ["sample", "primer", "bc_", "gt_", "zyg_", "length_consistent",
             "het_hom_consistent", "delta_bp", "template_len_", "raw_n_reads_", "n_reads_"]
    for row in bad_rows:
        sample = row.get("sample", "")
        primer = row.get("primer", "")
        case = {
            "key": f"{sample}|{primer}",
            "sample": sample,
            "primer": primer,
            "barcodes": {r: row.get(f"bc_{r}", "") for r in runs},
            "calls": {},
            "consistency": {k: v for k, v in row.items()
                            if not k.startswith(("bc_",))},
            "regions_compare": [],
            "regions_diag": {},
            "raw_len_counts": {},
            "vec_counts": {},
            "reference_seq": {},
            "read_seq_classes": {},
            "read_total": {},
            "flags": [],
            "auto_clues": [],
        }
        parsed_by_run = {}
        for r in runs:
            bc = row.get(f"bc_{r}", "")
            crow = calls_by_run[r].get((bc, primer), {})
            case["calls"][r] = {
                "genotype": row.get(f"gt_{r}", crow.get("genotype", "")),
                "zygosity": row.get(f"zyg_{r}", crow.get("zygosity", "")),
                "n_reads": row.get(f"n_reads_{r}", crow.get("n_reads", "")),
                "raw_n_reads": row.get(f"raw_n_reads_{r}", ""),
                "template_len": row.get(f"template_len_{r}", crow.get("template_len", "")),
                "region_summary": crow.get("region_summary", ""),
            }
            parsed_by_run[r] = parse_region_summary(crow.get("region_summary", ""))
            drec = diag_by_run[r].get((bc, primer), {})
            fq = find_amplicut_fastq(result_dir, r, bc, primer)
            seqs = load_fastq_seqs(fq)
            classes, n_seq = top_sequence_classes(seqs, max_classes=4)
            case["read_seq_classes"][r] = classes
            case["read_total"][r] = n_seq
            if not case.get("reference_seq"):
                ref_name, ref_seq = pick_reference_sequence(ref_fasta, primer)
                if ref_seq:
                    case["reference_seq"] = {
                        "name": ref_name,
                        "length": len(ref_seq),
                        "seq": ref_seq,
                        "fasta": ref_fasta_path or "",
                    }
            regs = []
            for reg in drec.get("regions", []):
                adj = dist_top(reg.get("counts_adj", {}))
                raw = dist_top(reg.get("counts_raw", {}))
                regs.append({
                    "idx": reg.get("idx"),
                    "start": reg.get("start"),
                    "end": reg.get("end"),
                    "span": reg.get("span"),
                    "motifs": reg.get("motifs"),
                    "unit": reg.get("unit"),
                    "k_left": reg.get("k_left"),
                    "k_right": reg.get("k_right"),
                    "n_missing": reg.get("n_missing"),
                    "counts_adj": adj,
                    "counts_raw": raw,
                    "counts_adj_total": total(adj),
                    "peaks_adj": peak_items(reg.get("counts_adj", {}), 6),
                })
            case["regions_diag"][r] = regs
            case["raw_len_counts"][r] = dist_top(drec.get("raw_len_counts", {}))
            vecs = []
            for vk, vc in (drec.get("vec_counts") or {}).items():
                try:
                    vec = [int(x.strip()) for x in str(vk).split(",") if x.strip() != ""]
                    vecs.append({"vec": vec, "count": int(vc)})
                except (TypeError, ValueError):
                    continue
            vecs.sort(key=lambda x: (-x["count"], x["vec"]))
            case["vec_counts"][r] = vecs

        # Region-level comparison by index
        idxs = sorted({reg["idx"] for r in runs for reg in parsed_by_run[r]
                       if reg.get("idx") is not None})
        for idx in idxs:
            entry = {"idx": idx, "calls": {}, "differs": False}
            vals = []
            for r in runs:
                match = next((x for x in parsed_by_run[r] if x.get("idx") == idx), None)
                if match:
                    entry["calls"][r] = match
                    vals.append((match.get("alleles"), match.get("zygosity")))
                    # diag coords/motifs
                    drec = diag_by_run[r].get((row.get(f"bc_{r}", ""), primer), {})
                    m = region_map_from_diag(drec).get(idx)
                    if m and "meta" not in entry:
                        entry["meta"] = {
                            "start": m.get("start"),
                            "end": m.get("end"),
                            "span": m.get("span"),
                            "motifs": m.get("motifs"),
                            "unit": m.get("unit"),
                        }
                else:
                    entry["calls"][r] = None
                    vals.append(None)
            entry["differs"] = len(set(vals)) > 1
            if entry["differs"]:
                case["flags"].append(f"region_R{idx}_differs")
            case["regions_compare"].append(entry)

        # Special NO_SSR comparison
        for r in runs:
            for reg in parsed_by_run[r]:
                if reg.get("special"):
                    case.setdefault("special_regions", {}).setdefault(r, []).append(reg)

        # Flags
        if row.get("het_hom_consistent") == "yes":
            case["flags"].append("length_only_het_hom_same")
        elif row.get("het_hom_consistent") == "no":
            case["flags"].append("het_hom_also_differs")
        tl = {r: row.get(f"template_len_{r}") for r in runs}
        if len(set(tl.values())) > 1:
            case["flags"].append("template_len_differs")
        for r in runs:
            try:
                if int(row.get(f"n_reads_{r}", 0) or 0) < 100:
                    case["flags"].append(f"low_n_reads_{r}")
            except ValueError:
                pass

        # Auto clues
        for entry in case["regions_compare"]:
            if not entry["differs"]:
                continue
            idx = entry["idx"]
            units = []
            if entry.get("meta") and entry["meta"].get("unit"):
                try:
                    units.append(int(entry["meta"]["unit"]))
                except (TypeError, ValueError):
                    pass
            for r in runs:
                for reg in case["regions_diag"].get(r, []):
                    if reg.get("idx") == idx and reg.get("unit"):
                        try:
                            units.append(int(reg["unit"]))
                        except (TypeError, ValueError):
                            pass
            call_txt = " vs ".join(
                f"{r}={entry['calls'][r].get('alleles')}({entry['calls'][r].get('zygosity')})"
                if entry["calls"].get(r) else f"{r}=无"
                for r in runs
            )
            clue = f"R{idx} 分型不同：{call_txt}"
            # collect peak lengths to see whether both runs contain both alleles
            all_peak_lens = set()
            per_peak = {}
            for r in runs:
                reg = next((x for x in case["regions_diag"].get(r, [])
                            if x.get("idx") == idx), None)
                if reg:
                    lens = [l for l, c in reg.get("peaks_adj", [])]
                    per_peak[r] = set(lens)
                    all_peak_lens |= set(lens)
            if len(per_peak) == 2 and all(len(v) > 0 for v in per_peak.values()):
                only_r1 = sorted(per_peak[runs[0]] - per_peak[runs[1]])
                only_r2 = sorted(per_peak[runs[1]] - per_peak[runs[0]])
                shared = sorted(per_peak[runs[0]] & per_peak[runs[1]])
                clue += f"；共同主要峰长度={shared}"
                if only_r1:
                    clue += f"；仅{runs[0]}前几大峰含={only_r1}"
                if only_r2:
                    clue += f"；仅{runs[1]}前几大峰含={only_r2}"
            if units:
                clue += f"；重复单元长度 unit={sorted(set(units))}"
                # check if selected allele sets differ by unit
                try:
                    sets = []
                    for r in runs:
                        a = entry["calls"][r].get("alleles", "") if entry["calls"].get(r) else ""
                        vals = set()
                        for tok in re.split(r"[/,]", a):
                            tok = tok.strip()
                            if tok.isdigit():
                                vals.add(int(tok))
                        sets.append(vals)
                    if len(sets) == 2 and sets[0] != sets[1]:
                        diffs = sorted({abs(x - y) for x in sets[0] for y in sets[1] if x != y})
                        u = sorted(set(units))[0]
                        if diffs and all(d % u == 0 for d in diffs):
                            clue += f"；两次分型长度差均为 unit 的整数倍（差={diffs}），先排查相邻滑移峰选择"
                except Exception:
                    pass
            case["auto_clues"].append(clue)

        if case["flags"] and any(f == "template_len_differs" for f in case["flags"]):
            case["auto_clues"].append("整条扩增子模板长度 template_len 不同，需单独看 raw_len_counts（可能与引物修剪/模板选取有关）")

        cases.append(case)

    summary = {
        "total_loci": len(rows),
        "length_inconsistent": len(cases),
        "length_only_inconsistent": sum(1 for c in cases if "length_only_het_hom_same" in c["flags"]),
        "het_hom_also_inconsistent": sum(1 for c in cases if "het_hom_also_differs" in c["flags"]),
        "template_len_inconsistent": sum(1 for c in cases if "template_len_differs" in c["flags"]),
        "low_reads_cases": sum(1 for c in cases if any(f.startswith("low_n_reads_") for f in c["flags"])),
        "runs": runs,
        "inputs": {
            "consistency": consistency,
            "calls": {r: find_calls(result_dir, r) for r in runs},
            "diagnostics": diag_paths,
            "reference_fasta": ref_fasta_path,
        },
    }

    out = {
        "result_dir": result_dir,
        "generated_at": dt.datetime.now().isoformat(timespec="seconds"),
        "summary": summary,
        "cases": cases,
    }
    out_path = args.out or os.path.join(result_dir, "length_diff_cases.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=2)
    print(f"总位点 {summary['total_loci']}，长度不一致 {summary['length_inconsistent']} 个")
    print(f"仅长度不一致（het/hom 一致）{summary['length_only_inconsistent']}，"
          f"het/hom 也不一致 {summary['het_hom_also_inconsistent']}，"
          f"模板长度不一致 {summary['template_len_inconsistent']}，"
          f"低 reads 案例 {summary['low_reads_cases']}")
    for c in cases:
        print(f"  {c['sample']} · {c['primer']}: "
              + " / ".join(f"{r}={c['calls'][r]['genotype']}({c['calls'][r]['zygosity']})"
                           for r in runs)
              + "  flags=" + ",".join(c["flags"]))
    print(f"已写出: {out_path}")


if __name__ == "__main__":
    main()
