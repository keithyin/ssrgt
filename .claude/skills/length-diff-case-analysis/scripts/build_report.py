#!/usr/bin/env python3
"""Build a self-contained Chinese HTML report for length-inconsistent loci.

Usage:
  python3 build_report.py --cases <dir>/length_diff_cases.json \
      [--analysis <dir>/case_analysis.json] \
      --out <dir>/length_diff_analysis.html
"""
import argparse
import datetime as dt
import html
import json
import os


COLORS = ["#2563eb", "#d97706", "#059669", "#7c3aed"]
RUN_COLORS_LIGHT = ["#dbeafe", "#fef3c7"]


def esc(s):
    return html.escape(str(s) if s is not None else "")


def norm_key(k):
    return str(k).replace("·", "|").replace("__", "|").replace(" ", "")


def fmt_pct(x):
    return f"{x * 100:.1f}%"


def _nice_ymax(maxp):
    ymax = max(0.05, min(1.0, maxp * 1.15))
    for step in (0.01, 0.02, 0.05, 0.1, 0.2, 0.25, 0.5, 1.0):
        if ymax <= step:
            return step
    return 1.0


def _top_summary(d):
    total = sum(d.values()) or 1
    items = sorted(d.items(), key=lambda x: (-x[1], x[0]))
    return items, total


def build_svg_chart(series, title, max_labels=32, threshold=None, called=None, colors=None):
    """Grouped bar chart of length distributions.

    series: list of dict {label, dist:[[len,count],...], color}
    threshold: optional fraction (e.g. 0.15) drawn as a dashed horizontal line.
    called: optional dict {run_label: [allele lengths]} highlighted with outline.
    Returns HTML including an SVG chart plus "how to read / key finding" notes.
    """
    if not series:
        return '<p class="muted">（无分布数据）</p>'
    totals = {}
    per = []
    for s in series:
        d = {int(l): int(c) for l, c in s["dist"]}
        t = sum(d.values())
        totals[s["label"]] = t
        per.append((s, d))
    lens = sorted({l for s in series for l, _ in s["dist"]})
    if not lens:
        return '<p class="muted">（无分布数据）</p>'
    omitted = 0
    if len(lens) > max_labels:
        score = {l: sum(d.get(l, 0) for _, d in per) for l in lens}
        keep = set(sorted(lens, key=lambda l: (-score[l], l))[:max_labels])
        omitted = len(lens) - len(keep)
        lens = sorted(keep)

    W, H = 980, 360
    ml, mr, mt, mb = 60, 24, 54, 76
    pw, ph = W - ml - mr, H - mt - mb
    props = {}
    maxp = 0.0
    for s, d in per:
        t = sum(d.values()) or 1
        props[s["label"]] = {l: d.get(l, 0) / t for l in lens}
        maxp = max(maxp, max(props[s["label"]].values(), default=0))
    ymax = _nice_ymax(maxp)
    ticks = 4
    gw = pw / len(lens)
    bw = gw * 0.72 / len(series)
    out = [f'<figure class="chart"><figcaption>{esc(title)}</figcaption>']
    out.append(f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{esc(title)}" class="chart-svg">')
    # y grid + labels
    for i in range(ticks + 1):
        val = ymax * i / ticks
        y = mt + ph - (val / ymax) * ph
        out.append(f'<line x1="{ml}" y1="{y:.1f}" x2="{W - mr}" y2="{y:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        out.append(f'<text x="{ml - 8}" y="{y + 4:.1f}" text-anchor="end" font-size="11" fill="#6b7280">{val * 100:.0f}%</text>')
    # threshold line
    if threshold is not None and 0 < threshold <= ymax:
        ty = mt + ph - (threshold / ymax) * ph
        out.append(f'<line x1="{ml}" y1="{ty:.1f}" x2="{W - mr}" y2="{ty:.1f}" stroke="#dc2626" stroke-width="1.5" stroke-dasharray="6 4"/>')
        out.append(f'<text x="{W - mr - 4}" y="{ty - 5:.1f}" text-anchor="end" font-size="11" fill="#b91c1c">{esc(f"{threshold * 100:.0f}% 次要等位阈值")}</text>')
    # bars
    for gi, l in enumerate(lens):
        x0 = ml + gi * gw + (gw - bw * len(series)) / 2
        for si, (s, d) in enumerate(per):
            p = props[s["label"]].get(l, 0)
            h = (p / ymax) * ph if ymax else 0
            x = x0 + si * bw
            y = mt + ph - h
            count = d.get(l, 0)
            called_set = set(called.get(s["label"], []) if called else [])
            is_called = l in called_set
            stroke = ' stroke="#111827" stroke-width="1.8"' if is_called else ""
            out.append(
                f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(1.0, bw - 1):.1f}" height="{h:.1f}" '
                f'fill="{s["color"]}" rx="1.5"{stroke}><title>{esc(s["label"])} · 长度 {l} bp：{count} 条（{fmt_pct(p)}）</title></rect>'
            )
            if len(lens) <= 16 and count > 0:
                out.append(
                    f'<text x="{x + bw / 2:.1f}" y="{y - 4:.1f}" text-anchor="middle" font-size="9.5" fill="#374151">{count}</text>'
                )
    # x axis line
    out.append(f'<line x1="{ml}" y1="{mt + ph}" x2="{W - mr}" y2="{mt + ph}" stroke="#9ca3af"/>')
    # x labels
    step = 1 if len(lens) <= 24 else 2
    for gi, l in enumerate(lens):
        if gi % step:
            continue
        x = ml + gi * gw + gw / 2
        y = mt + ph + 16
        out.append(
            f'<text x="{x:.1f}" y="{y}" text-anchor="end" font-size="10" fill="#4b5563" '
            f'transform="rotate(-45 {x:.1f} {y})">{l}</text>'
        )
    # axis titles
    out.append(f'<text x="{ml + pw / 2}" y="{H - 8}" text-anchor="middle" font-size="11" fill="#4b5563">长度（bp）</text>')
    out.append(f'<text x="14" y="{mt + ph / 2}" text-anchor="middle" font-size="11" fill="#4b5563" transform="rotate(-90 14 {mt + ph / 2})">占该 run 有效 reads 的比例</text>')
    # legend
    lx = ml
    for s in series:
        out.append(f'<rect x="{lx}" y="14" width="12" height="12" fill="{s["color"]}" rx="2"/>')
        out.append(f'<text x="{lx + 17}" y="24" font-size="12" fill="#374151">{esc(s["label"])}（n={totals.get(s["label"], 0)}）</text>')
        lx += 200
    if called:
        cx = min(lx + 6, W - 230)
        out.append(f'<rect x="{cx}" y="14" width="12" height="12" fill="#fff" stroke="#111827" stroke-width="1.8" rx="2"/>')
        out.append(f'<text x="{cx + 17}" y="24" font-size="12" fill="#374151">深色描边 = 该 run 判定的等位</text>')
    out.append("</svg>")
    if omitted:
        out.append(f'<p class="muted small">为便于阅读，仅展示 reads 数最多的 {max_labels} 个长度，另有 {omitted} 个长度未画出（完整数据见 JSON/诊断文件）。</p>')
    out.append('<p class="chart-explain"><strong>怎么看：</strong>横轴是某个 SSR 区域测到的长度（bp）；纵轴是该长度的 reads 占本 run 有效 reads 的比例（不同 run 的 reads 总数不同，所以看比例而不是只看条数）；蓝、橙柱分别代表两个 run；柱顶数字是实际 reads 条数；'
               + ('红色虚线是杂合判定的 15% 次要等位阈值（次要长度占比达到它、且条数 ≥10，才可能被判成杂合）；' if threshold is not None else '')
               + ('深色描边的柱子是该 run 最终判出的等位长度。' if called else '')
               + '</p>')
    # key finding
    parts = []
    for s, d in per:
        t = sum(d.values()) or 1
        items = sorted(d.items(), key=lambda x: (-x[1], x[0]))[:3]
        top_txt = "、".join(f"{l} bp {c} 条（{fmt_pct(c / t)}）" for l, c in items)
        if called:
            called_set = sorted(set(called.get(s["label"], [])))
            ctxt = f"；判定等位 {('/'.join(map(str, called_set)) if called_set else '—')}"
        else:
            ctxt = ""
        parts.append(f"{s['label']}：{top_txt}{ctxt}")
    out.append(f'<p class="chart-finding"><strong>本图要点：</strong>{esc("。".join(parts))}。</p>')
    out.append("</figure>")
    return "".join(out)


REGION_FILLS = ["#dbeafe", "#ffedd5", "#dcfce7", "#ede9fe", "#fef9c3", "#cffafe"]
REGION_STROKES = ["#93c5fd", "#fdba74", "#86efac", "#c4b5fd", "#fde047", "#67e8f9"]


def _align_columns(ref, read):
    """Align read -> ref and return list of (ref_pos, ref_ch, read_ch).

    Uses longest-matching-block anchoring (difflib.SequenceMatcher) rather
    than a generic affine scorer: for amplicons that differ mainly by a large
    insertion plus small indels, generic scoring can split one large insertion
    into several small gaps against similar flanking bases, making the figure
    hard to read. SequenceMatcher keeps each insertion/deletion as one clean
    block. ref_pos is None for read-only insertions (ref gap).
    """
    import difflib
    cols = []
    sm = difflib.SequenceMatcher(None, ref, read, autojunk=False)
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            for k in range(i2 - i1):
                cols.append((i1 + k, ref[i1 + k], read[j1 + k]))
        elif tag == "replace":
            n = min(i2 - i1, j2 - j1)
            for k in range(n):
                cols.append((i1 + k, ref[i1 + k], read[j1 + k]))
            for k in range(n, i2 - i1):
                cols.append((i1 + k, ref[i1 + k], "-"))
            for k in range(n, j2 - j1):
                cols.append((None, "-", read[j1 + k]))
        elif tag == "delete":
            for i in range(i1, i2):
                cols.append((i, ref[i], "-"))
        elif tag == "insert":
            for j in range(j1, j2):
                cols.append((None, "-", read[j]))
    return cols if cols else None


def _merge_windows(intervals, flank=28, gap=8):
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1] + gap:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def build_alignment_figure(case, runs, colors):
    """Reference-vs-reads sequence alignment SVG (the intuitive main figure).

    All rows share ONE global column grid: every reference base gets a column,
    and every insertion boundary gets as many global insertion columns as the
    longest insertion among the displayed reads. This keeps rows with and
    without insertions vertically aligned (a naive per-row column index would
    shift rows without the insertion to the left after that point).
    """
    ref_info = case.get("reference_seq") or {}
    ref = ref_info.get("seq") or ""
    class_map = case.get("read_seq_classes") or {}
    if not ref or not any(class_map.get(r) for r in runs):
        return ""

    # Merge identical read sequences across runs so the same sequence type shows
    # both runs' counts on one row.
    merged = {}
    totals = {}
    for r in runs:
        totals[r] = case.get("read_total", {}).get(r) or 0
        if not totals[r]:
            try:
                totals[r] = int(case["calls"][r].get("n_reads", 0))
            except (TypeError, ValueError):
                totals[r] = 0
        for cls in class_map.get(r) or []:
            seq = cls.get("seq")
            if not seq:
                continue
            row = merged.setdefault(seq, {"seq": seq, "len": cls.get("len", len(seq)), "counts": {}, "pcts": {}})
            row["counts"][r] = cls.get("count", 0)
            row["pcts"][r] = cls.get("pct", 0.0)
    if not merged:
        return ""
    # Keep top classes by combined support, ensuring each run's top classes appear.
    must = set()
    for r in runs:
        cls = class_map.get(r) or []
        for c in cls[:2]:
            if c.get("seq"):
                must.add(c["seq"])
    ordered = sorted(merged.values(), key=lambda x: (-sum(x["counts"].values()), x["len"], x["seq"]))
    top = ordered[:4]
    for seq in must:
        row = merged.get(seq)
        if row and row not in top:
            top.append(row)

    def _parse_grid(cols):
        bases = ["-"] * len(ref)
        ins = {}
        boundary = 0
        for rp, _rc, qc in cols:
            if rp is None:
                ins.setdefault(boundary, []).append(qc)
            else:
                boundary = rp + 1
                bases[rp] = qc
        return bases, ins

    aligned_rows = []
    for row in top:
        cols = _align_columns(ref, row["seq"])
        if not cols:
            return ""
        bases, ins = _parse_grid(cols)
        aligned_rows.append({**row, "bases": bases, "ins": ins})

    regions = []
    for e in case.get("regions_compare", []):
        m = e.get("meta") or {}
        try:
            regions.append((int(e["idx"]), int(m["start"]), int(m["end"])))
        except (TypeError, ValueError, KeyError):
            continue
    if not regions:
        regions = [(0, 0, len(ref))]
    intervals = [(max(0, st - 20), min(len(ref), en + 20)) for _, st, en in regions]
    windows = _merge_windows(intervals)

    # Build ONE global column layout shared by every row.
    # A column is either a reference base (rp not None) or an insertion slot
    # (rp None) at boundary `b` (insertion between ref[b-1] and ref[b]).
    max_ins = {}
    for it in aligned_rows:
        for b, chars in it["ins"].items():
            max_ins[b] = max(max_ins.get(b, 0), len(chars))
    global_cols = []
    for b in range(len(ref) + 1):
        for k in range(max_ins.get(b, 0)):
            global_cols.append({"rp": None, "boundary": b, "ins_k": k, "anchor": max(0, b - 1)})
        if b < len(ref):
            global_cols.append({"rp": b, "boundary": b, "ins_k": None, "anchor": b})

    label_w = 196
    cw = 9.4
    max_cols = 110
    row_h = 19
    rows_n = 1 + len(aligned_rows)
    W = label_w + max_cols * cw + 26
    chunks = []
    for ws, we in windows:
        wcols = [c for c in global_cols if ws <= c["anchor"] < we]
        if not wcols:
            continue
        for start_i in range(0, len(wcols), max_cols):
            chunks.append((ws, we, start_i, wcols[start_i:start_i + max_cols]))

    chunk_h = 30 + rows_n * row_h + 12
    H = 24 + len(chunks) * chunk_h + 10
    title = "序列比对图：参考序列 vs 两个 run 的主要 reads"
    out = [f'<figure class="chart"><figcaption>{esc(title)}</figcaption>']
    out.append(f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{esc(title)}" class="chart-svg" style="max-height:None">')
    out.append(f'<text x="8" y="16" font-size="12" fill="#374151">参考 {esc(ref_info.get("name") or case["primer"])} 共 {len(ref)} bp；下方每行是一条代表性 read（按完整序列去重后最常见，左侧为各 run 条数）；所有行共用同一列坐标</text>')
    y_base = 24
    for ci, (ws, we, start_i, chunk_cols) in enumerate(chunks):
        y0 = y_base + ci * chunk_h
        ref_positions = [c["rp"] for c in chunk_cols if c["rp"] is not None]
        if ref_positions:
            p0, p1 = min(ref_positions), max(ref_positions)
            out.append(f'<text x="{label_w}" y="{y0 + 11}" font-size="9.5" fill="#6b7280">参考坐标 {p0}–{p1 + 1}（从第 {start_i + 1} 列起）</text>')
        # region highlight rects spanning all rows
        y_rows_top = y0 + 16
        for ridx, st, en in regions:
            idxs = [i for i, c in enumerate(chunk_cols) if c["rp"] is not None and st <= c["rp"] < en]
            if not idxs:
                continue
            x1 = label_w + min(idxs) * cw
            x2 = label_w + (max(idxs) + 1) * cw
            fill = REGION_FILLS[ridx % len(REGION_FILLS)]
            stroke = REGION_STROKES[ridx % len(REGION_STROKES)]
            out.append(f'<rect x="{x1:.1f}" y="{y_rows_top:.1f}" width="{max(2, x2 - x1):.1f}" height="{rows_n * row_h - 2}" fill="{fill}" stroke="{stroke}" stroke-width="1" rx="2" opacity="0.75"/>')
            out.append(f'<text x="{x1 + 3:.1f}" y="{y_rows_top - 2:.1f}" font-size="9.5" fill="#374151">R{ridx} [{st},{en}) 参考长 {en - st} bp</text>')
        # row labels + characters
        for ri in range(rows_n):
            y = y_rows_top + ri * row_h + 13
            item = None if ri == 0 else aligned_rows[ri - 1]
            if ri == 0:
                out.append(f'<text x="8" y="{y}" font-size="11" font-weight="600" fill="#111827">参考 {esc(ref_info.get("name") or "")}</text>')
            else:
                counts_txt = " / ".join(str(item["counts"].get(r, 0)) for r in runs)
                lab = f'{item["len"]} bp · {counts_txt} 条'
                out.append(f'<text x="8" y="{y}" font-size="10" fill="#374151">{esc(lab)}</text>')
            for i, col in enumerate(chunk_cols):
                x = label_w + (i + 0.5) * cw
                rp = col["rp"]
                if ri == 0:
                    if rp is None:
                        out.append(f'<text x="{x:.1f}" y="{y}" text-anchor="middle" font-size="10" fill="#9ca3af">-</text>')
                    else:
                        out.append(f'<text x="{x:.1f}" y="{y}" text-anchor="middle" font-size="10" fill="#111827">{esc(ref[rp])}</text>')
                    continue
                if rp is None:
                    chars = item["ins"].get(col["boundary"], [])
                    k = col["ins_k"]
                    if k < len(chars):
                        ch = chars[k]
                        out.append(f'<rect x="{x - cw / 2:.1f}" y="{y - 11}" width="{cw:.1f}" height="14" fill="#f3e8ff"/>')
                        out.append(f'<text x="{x:.1f}" y="{y}" text-anchor="middle" font-size="10" fill="#6d28d9" font-weight="600">{esc(ch)}</text>')
                    else:
                        # this read has no extra base at this insertion slot
                        out.append(f'<text x="{x:.1f}" y="{y}" text-anchor="middle" font-size="10" fill="#cbd5e1">·</text>')
                else:
                    rc = ref[rp]
                    qc = item["bases"][rp]
                    if qc == "-":
                        out.append(f'<rect x="{x - cw / 2:.1f}" y="{y - 11}" width="{cw:.1f}" height="14" fill="#fee2e2"/>')
                        out.append(f'<text x="{x:.1f}" y="{y}" text-anchor="middle" font-size="10" fill="#b91c1c" font-weight="600">-</text>')
                    elif qc != rc:
                        out.append(f'<rect x="{x - cw / 2:.1f}" y="{y - 11}" width="{cw:.1f}" height="14" fill="#fef3c7"/>')
                        out.append(f'<text x="{x:.1f}" y="{y}" text-anchor="middle" font-size="10" fill="#b45309" font-weight="600">{esc(qc)}</text>')
                    else:
                        out.append(f'<text x="{x:.1f}" y="{y}" text-anchor="middle" font-size="10" fill="#9ca3af">{esc(qc)}</text>')
        out.append(f'<line x1="8" y1="{y0 + chunk_h - 4}" x2="{W - 8}" y2="{y0 + chunk_h - 4}" stroke="#e5e7eb"/>')
    out.append("</svg>")
    out.append('<p class="chart-explain"><strong>怎么看：</strong>最上面一行是参考序列（彩色底纹标出每个 SSR 区域 R0/R1/R2 在参考上的范围和参考长度）；下面每一行是一类代表性 read 与参考序列逐碱基比对的结果，左边标出该 read 的总长度以及它在 '
               + esc(" / ".join(runs)) + ' 中各自出现的条数。所有行共用同一套列坐标：每个参考碱基占一列，参考上原本没有的插入位点在所有行中留出相同的列。字符颜色：灰色 = 和参考完全相同的碱基；红色 "-" = read 在该参考位置缺失；橙红色字母 = 与参考不同的替换碱基；紫色字母 = read 比参考多出的插入碱基；浅灰色 "·" = 该 read 在这个插入位点没有多出的碱基（不是缺失，也不是错误）。每一块横排是从左到右的连续参考坐标，太长时会自动分段显示。</p>')
    # automatic per-row difference check (helps verify the figure at a glance)
    diff_lines = []
    for item in aligned_rows:
        ins_desc = []
        for b in sorted(item["ins"]):
            chars = item["ins"][b]
            ins_desc.append(f"参考坐标 {b} 前插入 {len(chars)} bp（{''.join(chars)}）")
        del_desc = []
        rp = 0
        while rp < len(ref):
            if item["bases"][rp] == "-":
                st = rp
                rp += 1
                while rp < len(ref) and item["bases"][rp] == "-":
                    rp += 1
                del_desc.append(f"参考坐标 {st}–{rp} 缺失 {rp - st} bp")
            else:
                rp += 1
        sub_desc = [
            f"参考坐标 {i} 替换为 {item['bases'][i]}"
            for i in range(len(ref))
            if item["bases"][i] != "-" and item["bases"][i] != ref[i]
        ]
        parts_i = ins_desc + del_desc + sub_desc
        if parts_i:
            diff_lines.append(f"{item['len']} bp：" + "；".join(parts_i))
        else:
            diff_lines.append(f"{item['len']} bp：与参考序列完全一致（0 处差异）")
    out.append('<p class="chart-explain"><strong>逐行差异核对（自动生成）：</strong>' + esc("。".join(diff_lines)) + '。</p>')
    # sequence class table
    rows_html = []
    for item in aligned_rows:
        cells = []
        for r in runs:
            c = item["counts"].get(r, 0)
            t = totals.get(r) or 1
            cells.append(f"{c} 条（{fmt_pct(c / t)}）")
        rows_html.append(
            "<tr>"
            f"<td>{item['len']} bp</td>"
            + "".join(f"<td>{esc(x)}</td>" for x in cells)
            + "</tr>"
        )
    out.append('<details class="details" open><summary>序列类型统计（按完整 read 序列去重，展示最常见的几类）</summary><table class="data"><thead><tr><th>read 长度</th>'
               + "".join(f"<th>{esc(r)}</th>" for r in runs) + "</tr></thead><tbody>"
               + "".join(rows_html) + "</tbody></table></details>")
    # finding
    parts = []
    for r in runs:
        cls = class_map.get(r) or []
        t = totals.get(r) or 1
        txt = "、".join(f"{c['len']} bp {c['count']} 条（{fmt_pct(c['count'] / t)}）" for c in cls[:3])
        parts.append(f"{r}：{txt}")
    shared = [it for it in aligned_rows if all(it["counts"].get(r, 0) > 0 for r in runs)]
    out.append(f'<p class="chart-finding"><strong>本图要点：</strong>{esc("；".join(parts))}。'
               + (f' 两个 run 共有的主要 read 序列类型有 {len(shared)} 类，可以直接对照上方图中同一行序列在两个 run 的条数。' if len(runs) > 1 else '')
               + '</p></figure>')
    return "".join(out)


def build_genotype_chart(case, runs, colors):
    """Horizontal bar chart comparing final genotype length(s) per run."""
    data = []
    for i, r in enumerate(runs):
        gt = str(case["calls"][r].get("genotype", "")).strip()
        vals = []
        for tok in gt.replace("|", "/").split("/"):
            tok = tok.strip()
            if tok.isdigit():
                vals.append(int(tok))
        data.append((r, vals, case["calls"][r].get("zygosity", ""), colors[i % len(colors)]))
    all_vals = [v for _, vals, _, _ in data for v in vals]
    if not all_vals:
        return ""
    W = 980
    row_h = 54
    H = 70 + row_h * len(data)
    ml, mr = 170, 60
    maxv = max(all_vals) or 1
    title = "最终分型长度对比（genotype）"
    out = [f'<figure class="chart"><figcaption>{esc(title)}</figcaption>']
    out.append(f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{esc(title)}" class="chart-svg">')
    for i, (r, vals, zyg, color) in enumerate(data):
        cy = 52 + i * row_h
        out.append(f'<text x="{ml - 10}" y="{cy + 5}" text-anchor="end" font-size="12" fill="#374151">{esc(r)}</text>')
        for j, v in enumerate(sorted(vals)):
            bw = (v / maxv) * (W - ml - mr)
            y = cy - 14 + j * 18 if len(vals) > 1 else cy - 7
            out.append(f'<rect x="{ml}" y="{y}" width="{max(2, bw):.1f}" height="14" fill="{color}" rx="3" opacity="{0.9 if j == 0 else 0.62}"/>')
            out.append(f'<text x="{ml + max(2, bw) + 6:.1f}" y="{y + 11}" font-size="11.5" fill="#111827">{v} bp</text>')
        out.append(f'<text x="{W - 10}" y="{cy + 5}" text-anchor="end" font-size="12" fill="#6b7280">{esc(zyg)}</text>')
    out.append("</svg>")
    out.append('<p class="chart-explain"><strong>怎么看：</strong>每一行是一个 run；横条长度表示该 run 最终报告的 SSR 分型长度（bp），杂合时画两根横条（两个等位），纯合只有一根；横轴越长表示判出的等位长度越长。最终分型长度等于各 SSR 区域判定长度之和，所以两根横条长短不同说明程序认为两条染色体上各区域长度组合不同。</p>')
    finding = "；".join(f"{r} 判为 {case['calls'][r].get('genotype')}（{zyg}）" for r, vals, zyg, _ in data)
    out.append(f'<p class="chart-finding"><strong>本图要点：</strong>{esc(finding)}。</p></figure>')
    return "".join(out)


def build_vector_chart(case, runs, colors):
    """Grouped bar chart of multi-region per-read length vectors (vec_counts)."""
    raw = case.get("vec_counts") or {}
    if not raw or all(not raw.get(r) for r in runs):
        return ""
    # aggregate per run
    per = []
    totals = {}
    for r in runs:
        d = {}
        for item in raw.get(r, []) or []:
            vec = tuple(item.get("vec", []))
            d[vec] = d.get(vec, 0) + int(item.get("count", 0))
        per.append((r, d))
        totals[r] = sum(d.values())
    all_vecs = {v for _, d in per for v in d}
    if not all_vecs:
        return ""
    score = {v: sum(d.get(v, 0) for _, d in per) for v in all_vecs}
    vecs = sorted(all_vecs, key=lambda v: (-score[v], v))[:12]
    W, H = 980, 360
    ml, mr, mt, mb = 60, 24, 54, 88
    pw, ph = W - ml - mr, H - mt - mb
    props = {}
    maxp = 0.0
    for r, d in per:
        t = totals[r] or 1
        props[r] = {v: d.get(v, 0) / t for v in vecs}
        maxp = max(maxp, max(props[r].values(), default=0))
    ymax = _nice_ymax(maxp)
    ticks = 4
    gw = pw / len(vecs)
    bw = gw * 0.72 / len(runs)
    title = "多区域联合向量分布（同一条 read 同时量到的各区域长度组合）"
    out = [f'<figure class="chart"><figcaption>{esc(title)}</figcaption>']
    out.append(f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{esc(title)}" class="chart-svg">')
    for i in range(ticks + 1):
        val = ymax * i / ticks
        y = mt + ph - (val / ymax) * ph
        out.append(f'<line x1="{ml}" y1="{y:.1f}" x2="{W - mr}" y2="{y:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        out.append(f'<text x="{ml - 8}" y="{y + 4:.1f}" text-anchor="end" font-size="11" fill="#6b7280">{val * 100:.0f}%</text>')
    for gi, v in enumerate(vecs):
        x0 = ml + gi * gw + (gw - bw * len(runs)) / 2
        for si, (r, d) in enumerate(per):
            p = props[r].get(v, 0)
            h = (p / ymax) * ph if ymax else 0
            x = x0 + si * bw
            y = mt + ph - h
            count = d.get(v, 0)
            out.append(
                f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(1.0, bw - 1):.1f}" height="{h:.1f}" '
                f'fill="{colors[si % len(colors)]}" rx="1.5"><title>{esc(r)} · 向量 {esc(v)}：{count} 条（{fmt_pct(p)}）</title></rect>'
            )
            if len(vecs) <= 12 and count > 0:
                out.append(f'<text x="{x + bw / 2:.1f}" y="{y - 4:.1f}" text-anchor="middle" font-size="9.5" fill="#374151">{count}</text>')
    out.append(f'<line x1="{ml}" y1="{mt + ph}" x2="{W - mr}" y2="{mt + ph}" stroke="#9ca3af"/>')
    for gi, v in enumerate(vecs):
        x = ml + gi * gw + gw / 2
        y = mt + ph + 16
        ssum = sum(v)
        label = "(" + ",".join(map(str, v)) + f") Σ{ssum}"
        out.append(
            f'<text x="{x:.1f}" y="{y}" text-anchor="end" font-size="10" fill="#4b5563" '
            f'transform="rotate(-35 {x:.1f} {y})">{esc(label)}</text>'
        )
    out.append(f'<text x="{ml + pw / 2}" y="{H - 8}" text-anchor="middle" font-size="11" fill="#4b5563">每一条 read 在各 SSR 区域量到的长度组合（向量）</text>')
    out.append(f'<text x="14" y="{mt + ph / 2}" text-anchor="middle" font-size="11" fill="#4b5563" transform="rotate(-90 14 {mt + ph / 2})">占该 run 有效 reads 的比例</text>')
    lx = ml
    for si, (r, d) in enumerate(per):
        out.append(f'<rect x="{lx}" y="14" width="12" height="12" fill="{colors[si % len(colors)]}" rx="2"/>')
        out.append(f'<text x="{lx + 17}" y="24" font-size="12" fill="#374151">{esc(r)}（n={totals.get(r, 0)}）</text>')
        lx += 200
    out.append("</svg>")
    out.append('<p class="chart-explain"><strong>怎么看：</strong>横轴括号里依次是第 0、1、2…个 SSR 区域在同一条 read 上同时量到的长度（bp），Σ 是这些长度之和，也就是这条 read 对应的总 SSR 长度；纵轴是该组合占本 run 有效 reads 的比例。单区域分布图只看一个区域；这张图把同一条 read 上各区域的实际组合画出来，用来检查两个区域的长度变化是不是“绑在一起”出现（相位/连锁），以及程序最终拼出的基因型是否真有完整 read 组合支持。</p>')
    parts = []
    for r, d in per:
        t = totals[r] or 1
        items = sorted(d.items(), key=lambda x: (-x[1], x[0]))[:3]
        txt = "、".join("(" + ",".join(map(str, v)) + f") Σ{sum(v)} 共 {c} 条（{fmt_pct(c / t)}）" for v, c in items)
        parts.append(f"{r}：{txt}")
    out.append(f'<p class="chart-finding"><strong>本图要点：</strong>{esc("。".join(parts))}。</p></figure>')
    return "".join(out)


def build_raw_chart(case, runs, colors):
    """Read-length distribution chart with explanatory notes."""
    raw_series = []
    for i, r in enumerate(runs):
        if case.get("raw_len_counts", {}).get(r):
            raw_series.append({
                "label": r,
                "dist": case["raw_len_counts"][r],
                "color": colors[i % len(colors)],
            })
    if not raw_series:
        return ""
    title = "整条扩增子 read 长度分布（raw_len_counts）"
    html_chart = build_svg_chart(raw_series, title)
    # replace generic explanation with a tailored one
    html_chart = html_chart.replace(
        '<p class="chart-explain"><strong>怎么看：</strong>横轴是某个 SSR 区域测到的长度（bp）；',
        '<p class="chart-explain"><strong>怎么看：</strong>横轴是整条 read 的长度（bp，未经 SSR 区域切分），纵轴是该长度的 reads 占本 run 有效 reads 的比例，柱顶数字是条数；蓝、橙柱分别代表两个 run。这张图用来判断整条扩增子的长度结构是否一致（例如有没有整体长度偏移、额外峰或某一个 run 特有成簇的异常长度）。'
    )
    return html_chart


def counts_table(case, runs):
    """Render per-region top counts table for differing regions."""
    rows = []
    diff_idxs = [e["idx"] for e in case.get("regions_compare", []) if e.get("differs")]
    for idx in diff_idxs:
        cells = []
        for r in runs:
            reg = next((x for x in case.get("regions_diag", {}).get(r, [])
                        if x.get("idx") == idx), None)
            if not reg:
                cells.append('<td class="muted">无诊断数据</td>')
                continue
            peaks = sorted(reg.get("counts_adj", []), key=lambda x: (-x[1], x[0]))[:8]
            total = reg.get("counts_adj_total", 0) or 1
            items = "；".join(f"{l} bp：{c} 条（{fmt_pct(c / total)}）" for l, c in peaks)
            cells.append(f"<td>{items or '（空）'}</td>")
        rows.append(
            f"<tr><td>R{idx}</td>" + "".join(cells) + "</tr>"
        )
    if not rows:
        return ""
    head = "".join(f"<th>{esc(r)}</th>" for r in runs)
    return (
        '<table class="data"><thead><tr><th>差异区域</th>'
        + head
        + "</tr></thead><tbody>"
        + "".join(rows)
        + "</tbody></table>"
    )


def render_case(case, runs, analysis_case, idx):
    sample, primer = case["sample"], case["primer"]
    anchor = f"case-{sample}-{primer}"
    a = analysis_case or {}
    flags = case.get("flags", [])
    flag_text = {
        "length_only_het_hom_same": "仅长度不同，het/hom 一致",
        "het_hom_also_differs": "het/hom 也不一致",
        "template_len_differs": "整条扩增子模板长度不同",
    }
    badges = []
    for f in flags:
        if f in flag_text:
            badges.append(f'<span class="badge badge-warn">{flag_text[f]}</span>')
        elif f.startswith("low_n_reads_"):
            badges.append(f'<span class="badge badge-red">低 reads：{esc(f.split("low_n_reads_")[1])}</span>')
        elif f.startswith("region_R"):
            badges.append(f'<span class="badge">{esc(f.replace("_", " "))}</span>')

    calls = case["calls"]
    genotype_line = " / ".join(
        f"{r}：{esc(calls[r]['genotype'])}（{esc(calls[r]['zygosity'])}）" for r in runs
    )
    conclusion = a.get("conclusion") or (
        f"两次 run 的 SSR 分型长度不一致：{genotype_line}。"
        "自动线索见下方，根因结论尚未人工填写。"
    )
    root_cause = a.get("root_cause", "")

    out = [f'<article class="case" id="{anchor}">']
    out.append(
        f'<h2><span class="case-no">案例 {idx}</span> {esc(sample)} × {esc(primer)} '
        + "".join(badges) + "</h2>"
    )
    out.append(f'<div class="conclusion"><strong>一句话结论：</strong>{esc(conclusion)}'
               + (f'<div class="root-cause">根因类别：{esc(root_cause)}</div>' if root_cause else "")
               + "</div>")

    # 1. background table
    out.append('<h3>1. 背景：两次 run 的基本信息</h3>')
    out.append('<table class="data"><thead><tr><th>项目</th>'
               + "".join(f"<th>{esc(r)}</th>" for r in runs)
               + "</tr></thead><tbody>")
    meta_rows = [
        ("barcode（该样品在该 run 的文件名）", lambda r: case["barcodes"].get(r, "")),
        ("分型长度 genotype（bp）", lambda r: calls[r]["genotype"]),
        ("杂合/纯合 zygosity", lambda r: calls[r]["zygosity"]),
        ("进入分型的 reads 数 n_reads", lambda r: calls[r]["n_reads"]),
        ("分型前 reads 数 raw_n_reads", lambda r: calls[r]["raw_n_reads"]),
        ("整条扩增子模板长度 template_len（bp）", lambda r: calls[r]["template_len"]),
        ("逐区域明细 region_summary", lambda r: calls[r]["region_summary"]),
    ]
    for label, getter in meta_rows:
        out.append(f"<tr><td>{esc(label)}</td>"
                   + "".join(f"<td>{esc(getter(r))}</td>" for r in runs) + "</tr>")
    out.append("</tbody></table>")

    # 2. region comparison
    out.append('<h3>2. 现象：差异落在哪个 SSR 区域</h3>')
    out.append('<p class="note">SSR 区域（region）是参考序列上程序检出的一段串联重复；'
               '“分型长度”是各区域长度之和。下表把每个区域在两次 run 的分型长度拆开对比。</p>')
    out.append('<table class="data"><thead><tr><th>区域</th><th>位置 / 重复单元</th>'
               + "".join(f"<th>{esc(r)}</th>" for r in runs)
               + "<th>是否不同</th></tr></thead><tbody>")
    for e in case.get("regions_compare", []):
        idx_r = e["idx"]
        meta = e.get("meta", {})
        meta_txt = ""
        if meta:
            meta_txt = f"参考位置 {meta.get('start')}–{meta.get('end')}，span={meta.get('span')} bp，motif={meta.get('motifs')}，unit={meta.get('unit')}"
        cells = []
        for r in runs:
            cr = e["calls"].get(r)
            if cr:
                cells.append(f"<td>{esc(cr.get('alleles'))}（{esc(cr.get('zygosity'))}）</td>")
            else:
                cells.append('<td class="muted">无</td>')
        diff_txt = '<span class="bad">不同</span>' if e.get("differs") else '<span class="ok">一致</span>'
        out.append(f"<tr class='{'row-diff' if e.get('differs') else ''}'><td>R{idx_r}</td>"
                   f"<td>{esc(meta_txt)}</td>" + "".join(cells) + f"<td>{diff_txt}</td></tr>")
    out.append("</tbody></table>")
    if case.get("special_regions"):
        out.append('<p class="note">特殊区域记录：' + esc(json.dumps(case["special_regions"], ensure_ascii=False)) + "</p>")

    # 3. primary evidence figure: reference-vs-reads sequence alignment
    out.append('<h3>3. 证据图：参考序列与 reads 的比对示意图</h3>')
    out.append('<p class="note">这张图把参考序列和两个 run 的主要 read 序列直接摆在一起逐碱基对齐：'
               '彩色底纹是参考上的 SSR 区域，红色/紫色标出 read 相对参考的缺失、替换或插入，'
               '每行左侧是该类 read 在两个 run 中的条数。看这一张图就能直观判断差异发生在哪个区域、什么序列变化，'
               '以及两个 run 的 reads 到底是不是同一批序列。</p>')
    align_html = build_alignment_figure(case, runs, COLORS)
    if align_html:
        out.append(align_html)
    else:
        out.append('<p class="muted">缺少参考序列或原始 reads（请检查 amplicut fastq 和 reference FASTA 路径），退化为显示差异区域长度分布：</p>')
        diff_regions = [e for e in case.get("regions_compare", []) if e.get("differs")]
        for e in diff_regions:
            idx_r = e["idx"]
            series = []
            called_map = {}
            for i, r in enumerate(runs):
                reg = next((x for x in case.get("regions_diag", {}).get(r, [])
                            if x.get("idx") == idx_r), None)
                if reg:
                    series.append({
                        "label": r,
                        "dist": reg.get("counts_adj", []),
                        "color": COLORS[i % len(COLORS)],
                    })
                cr = e.get("calls", {}).get(r) or {}
                alleles = []
                for tok in str(cr.get("alleles", "")).replace("/", ",").split(","):
                    tok = tok.strip()
                    if tok.isdigit():
                        alleles.append(int(tok))
                if alleles:
                    called_map[r] = alleles
            out.append(build_svg_chart(
                series,
                f"R{idx_r} 区域长度分布（counts_adj，校正后长度计数）：" + " vs ".join(runs),
                threshold=0.15,
                called=called_map,
            ))

    tbl = counts_table(case, runs)
    if tbl:
        out.append('<details class="details"><summary>差异区域主要长度计数明细（前 8 个峰）</summary>' + tbl + "</details>")

    # 4. auto clues
    out.append('<h3>4. 自动线索（程序根据数据直接整理，需人工核实）</h3>')
    if case.get("auto_clues"):
        out.append('<ul class="clues">' + "".join(f"<li>{esc(c)}</li>" for c in case["auto_clues"]) + "</ul>")
    else:
        out.append('<p class="muted">脚本未生成额外线索，请结合区域表和分布图人工判断。</p>')

    # 5. manual analysis
    out.append('<h3>5. 根因分析、证据链与建议</h3>')
    if a:
        if a.get("cause"):
            out.append('<div class="prose">' + "".join(
                f"<p>{esc(p.strip())}</p>" for p in str(a["cause"]).split("\n\n") if p.strip()
            ) + "</div>")
        if a.get("evidence"):
            out.append('<div class="evidence-grid">')
            for ev in a["evidence"]:
                if isinstance(ev, dict):
                    t, x = ev.get("title", "证据"), ev.get("text", "")
                else:
                    t, x = "证据", str(ev)
                out.append(f'<div class="evidence"><strong>{esc(t)}</strong><p>{esc(x)}</p></div>')
            out.append("</div>")
        if a.get("recommendation"):
            out.append(f'<div class="recommend"><strong>建议：</strong>{esc(a["recommendation"])}</div>')
    else:
        out.append('<p class="muted">尚未填写人工根因分析（见 case_analysis.json）。</p>')

    out.append("</article>")
    return "".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", required=True)
    ap.add_argument("--analysis", default=None)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    with open(args.cases, encoding="utf-8") as fh:
        data = json.load(fh)
    analysis = {}
    if args.analysis and os.path.exists(args.analysis):
        with open(args.analysis, encoding="utf-8") as fh:
            analysis = json.load(fh)
    acases = {norm_key(k): v for k, v in analysis.get("cases", {}).items()}
    runs = data["summary"]["runs"]
    cases = data["cases"]
    summary = data["summary"]

    data_keys = {norm_key(c["key"]) for c in cases}
    missing_analysis = [c["key"] for c in cases if norm_key(c["key"]) not in acases]
    extra_analysis = [k for k in acases if k not in data_keys]

    overview_text = analysis.get("overview") or (
        f"本报告分析目录 {data['result_dir']} 中两次 run 的分型一致性结果。"
        f"共纳入比较 {summary['total_loci']} 个位点，其中 SSR 分型长度不一致 {summary['length_inconsistent']} 个"
        f"（仅长度不同、het/hom 仍一致 {summary['length_only_inconsistent']} 个；"
        f"het/hom 也不一致 {summary['het_hom_also_inconsistent']} 个）。"
        f"整条扩增子模板长度不一致 {summary['template_len_inconsistent']} 个。"
    )

    tiles = [
        ("比较位点总数", summary["total_loci"]),
        ("分型长度不一致", summary["length_inconsistent"]),
        ("仅长度不同（het/hom 一致）", summary["length_only_inconsistent"]),
        ("het/hom 也不一致", summary["het_hom_also_inconsistent"]),
        ("模板长度不一致", summary["template_len_inconsistent"]),
    ]
    tiles_html = "".join(
        f'<div class="tile"><div class="tile-num">{v}</div><div class="tile-label">{esc(k)}</div></div>'
        for k, v in tiles
    )

    rows_html = []
    for i, c in enumerate(cases, 1):
        anchor = f"case-{c['sample']}-{c['primer']}"
        diff_regions = [f"R{e['idx']}" for e in c.get("regions_compare", []) if e.get("differs")]
        ac = acases.get(norm_key(c["key"]), {})
        rows_html.append(
            "<tr>"
            f'<td><a href="#{anchor}">{esc(c["sample"])} · {esc(c["primer"])}</a></td>'
            + "".join(
                f"<td>{esc(c['calls'][r]['genotype'])}<span class='muted'>（{esc(c['calls'][r]['zygosity'])}）</span></td>"
                for r in runs
            )
            + f"<td>{esc(', '.join(diff_regions) or '—')}</td>"
            + f"<td>{esc(ac.get('root_cause', '待补充'))}</td>"
            + "</tr>"
        )

    cases_html = "".join(
        render_case(c, runs, acases.get(norm_key(c["key"])), i)
        for i, c in enumerate(cases, 1)
    )

    missing_note = ""
    if missing_analysis:
        missing_note = (
            '<div class="warnbox">以下位点还没写人工根因：' + esc("、".join(missing_analysis)) + "</div>"
        )
    extra_note = ""
    if extra_analysis:
        extra_note = (
            '<div class="warnbox">case_analysis.json 里有未在当前不一致列表中出现的键：'
            + esc("、".join(extra_analysis)) + "</div>"
        )

    doc = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>分型长度不一致案例分析</title>
<style>
:root {{ --blue:#2563eb; --ink:#111827; --muted:#6b7280; --line:#e5e7eb; --bg:#f8fafc; --card:#ffffff; }}
* {{ box-sizing: border-box; }}
body {{ margin:0; font-family: -apple-system, "PingFang SC", "Microsoft YaHei", "Noto Sans CJK SC", sans-serif; color:var(--ink); background:var(--bg); line-height:1.7; }}
header.top {{ background:linear-gradient(120deg,#1e3a8a,#2563eb); color:#fff; padding:34px 24px 26px; }}
header.top .inner {{ max-width:1100px; margin:0 auto; }}
header.top h1 {{ margin:0 0 8px; font-size:28px; letter-spacing:.5px; }}
header.top p {{ margin:4px 0; opacity:.9; font-size:13px; }}
main {{ max-width:1100px; margin:0 auto; padding:24px 20px 60px; }}
section.block {{ background:var(--card); border:1px solid var(--line); border-radius:10px; padding:20px 24px; margin-bottom:20px; }}
h2 {{ font-size:21px; margin:0 0 14px; padding-bottom:8px; border-bottom:2px solid var(--line); }}
h3 {{ font-size:16px; margin:22px 0 10px; color:#1f2937; }}
.tiles {{ display:flex; flex-wrap:wrap; gap:12px; margin:16px 0 4px; }}
.tile {{ flex:1 1 150px; background:#f1f5f9; border-radius:8px; padding:14px 12px; text-align:center; }}
.tile-num {{ font-size:26px; font-weight:700; color:var(--blue); }}
.tile-label {{ font-size:12px; color:var(--muted); }}
table.data {{ width:100%; border-collapse:collapse; margin:10px 0 6px; font-size:13.5px; }}
table.data th, table.data td {{ border:1px solid var(--line); padding:8px 10px; vertical-align:top; text-align:left; }}
table.data th {{ background:#f1f5f9; font-weight:600; }}
table.data tr:nth-child(even) td {{ background:#fafafa; }}
tr.row-diff td {{ background:#fff7ed !important; }}
.muted {{ color:var(--muted); }}
.small {{ font-size:12px; }}
.note {{ color:#4b5563; font-size:13px; background:#f8fafc; border-left:3px solid #cbd5e1; padding:8px 12px; }}
.bad {{ color:#b91c1c; font-weight:600; }}
.ok {{ color:#047857; font-weight:600; }}
.case {{ background:var(--card); border:1px solid var(--line); border-radius:10px; padding:22px 24px; margin-bottom:26px; }}
.case-no {{ display:inline-block; font-size:12px; background:#e0e7ff; color:#3730a3; border-radius:4px; padding:2px 8px; margin-right:8px; vertical-align:middle; }}
.badge {{ display:inline-block; font-size:11.5px; padding:2px 8px; border-radius:999px; background:#e5e7eb; color:#374151; margin-left:6px; vertical-align:middle; }}
.badge-warn {{ background:#fef3c7; color:#92400e; }}
.badge-red {{ background:#fee2e2; color:#991b1b; }}
.conclusion {{ background:#eff6ff; border-left:4px solid var(--blue); padding:12px 16px; border-radius:6px; margin-bottom:8px; }}
.root-cause {{ margin-top:6px; font-weight:600; color:#1e40af; }}
figure.chart {{ margin:16px 0; padding:10px; border:1px solid var(--line); border-radius:8px; background:#fff; }}
figure.chart figcaption {{ font-size:13px; font-weight:600; margin-bottom:4px; color:#374151; }}
.chart-svg {{ width:100%; height:auto; display:block; }}
.chart-explain {{ margin:8px 0 2px; padding:8px 12px; background:#f8fafc; border-left:3px solid #64748b; border-radius:4px; font-size:12.5px; color:#374151; }}
.chart-finding {{ margin:4px 0 0; padding:8px 12px; background:#eff6ff; border-left:3px solid #2563eb; border-radius:4px; font-size:13px; color:#1f2937; }}
.clues {{ margin:6px 0 0; padding-left:22px; }}
.clues li {{ margin:4px 0; }}
.details {{ margin:10px 0; }}
.details summary {{ cursor:pointer; color:var(--blue); font-size:13px; }}
.prose p {{ margin:10px 0; }}
.evidence-grid {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(300px,1fr)); gap:12px; margin:12px 0; }}
.evidence {{ background:#f8fafc; border:1px solid var(--line); border-radius:8px; padding:12px 14px; font-size:13.5px; }}
.evidence p {{ margin:6px 0 0; }}
.recommend {{ background:#ecfdf5; border-left:4px solid #059669; padding:10px 14px; border-radius:6px; margin-top:12px; }}
.warnbox {{ background:#fee2e2; border:1px solid #fca5a5; color:#991b1b; padding:10px 14px; border-radius:6px; margin:12px 0; font-size:13px; }}
.terms dl {{ display:grid; grid-template-columns:max-content 1fr; gap:6px 14px; margin:8px 0 0; font-size:13.5px; }}
.terms dt {{ font-weight:600; color:#1f2937; }}
.terms dd {{ margin:0; color:#374151; }}
.nav-table td a {{ color:var(--blue); text-decoration:none; font-weight:600; }}
.nav-table td a:hover {{ text-decoration:underline; }}
footer {{ color:var(--muted); font-size:12px; text-align:center; padding:20px; }}
@media print {{ body {{ background:#fff; }} .case, section.block {{ break-inside:avoid; }} }}
</style>
</head>
<body>
<header class="top"><div class="inner">
  <h1>分型长度不一致案例分析</h1>
  <p>结果目录：{esc(data['result_dir'])}</p>
  <p>生成的位点清单时间：{esc(data.get('generated_at', ''))} · 报告生成时间：{dt.datetime.now().isoformat(timespec='seconds')}</p>
  <p>参与比较的 run：{esc('、'.join(runs))}</p>
</div></header>
<main>

<section class="block">
  <h2>先看结论</h2>
  <p>{esc(overview_text)}</p>
  <div class="tiles">{tiles_html}</div>
  {missing_note}{extra_note}
  <p class="note">本报告只比较两个 run 之间的结果；“长度不一致”不等于“分型错了”，也可能是一次 run 的滑移峰选择不同或数据量不同。每个案例按“背景 → 差异区域 → 分布图 → 自动线索 → 根因与证据”的顺序展开。</p>
</section>

<section class="block terms">
  <h2>术语解释（说人话版）</h2>
  <dl>
    <dt>SSR（简单重复序列）</dt><dd>基因组里一小段“单元”连续重复多次的区域，例如 AGAGAG…；重复次数不同会让这段序列长度不同。</dd>
    <dt>重复单元 / motif / unit</dt><dd>反复出现的那段基本序列，例如 <code>AG</code>；<code>unit=2</code> 表示重复单元长 2 bp，长度每变 2 bp 就是多/少了一个重复单元。</dd>
    <dt>SSR 区域（region）</dt><dd>程序在参考序列上找到的每一段重复区域，编号为 R0、R1…；一个位点可能有多个区域。</dd>
    <dt>分型长度 genotype</dt><dd>这个位点最终判出的长度（bp）。纯合写一个数，杂合写两个等位长度，例如 <code>59/84</code>；多个区域时等于各区域分型长度之和。</dd>
    <dt>杂合 het / 纯合 hom / 判不出 no_call</dt><dd>het：两条染色体在这个区域的长度不同；hom：两条染色体长度相同；no_call：reads 太少或证据不足，程序不下结论。</dd>
    <dt>等位等位基因（allele）</dt><dd>同一位点上某条染色体携带的具体长度版本；杂合时有两个等位。</dd>
    <dt>单倍型与相位（phasing）</dt><dd>同一条染色体上相邻几个区域的版本组合在一起叫单倍型；相位指这些版本是否总在同一条 read 上一起出现。</dd>
    <dt>整条扩增子模板长度 template_len</dt><dd>包括引物外侧和所有 SSR 区域在内的整条扩增产物参考长度，不等于 SSR 分型长度。</dd>
    <dt>counts_adj / counts_raw</dt><dd>诊断文件里每个区域“测到的长度 → reads 条数”的直方图。adj 是经过边界归一化/校正后的计数，判型和作图主要看它；raw 是原始锚定测量计数。</dd>
    <dt>raw_len_counts</dt><dd>整条 read（不含引物或按流程处理后的插入段）的长度分布，用来观察扩增子整体长度变化。</dd>
    <dt>滑移 / stutter（PCR 滑移）</dt><dd>PCR 扩增重复序列时，聚合酶容易多复制或少复制一个重复单元，于是同一个真实等位会在检测时形成一个相邻长度的小峰群，叫滑移阶梯。</dd>
    <dt>EM（期望最大化）</dt><dd>一种迭代算法：先猜两个等位长度，再按每次观测长度的可能性反复调整，直到找到最能解释当前 reads 长度分布的等位组合。</dd>
    <dt>似然 / 对数似然（LL）</dt><dd>衡量“某个等位组合能多好地解释观测到的 reads 长度”的分数，越大越好。</dd>
    <dt>het_mode_guard / 相邻峰微调</dt><dd>判型程序在杂合模式下，如果相邻峰支持度更高，会尝试把所选等位挪到相邻峰；是否接受取决于似然损失是否超过阈值。</dd>
    <dt>kernel / 误差模型 / 面板（panel）</dt><dd>程序预先在校准数据里学到的“真实等位长度会以多大概率被测成偏长或偏短”的分布表；超出表内最大重复数时只能外推。</dd>
    <dt>reference_aligned 投影</dt><dd>把每条 read 与参考扩增子序列对齐，再按参考上预先定好的 SSR 区域坐标去量该区域长度；投影错位会让量到的长度偏大或偏小。</dd>
  </dl>
</section>

<section class="block">
  <h2>不一致位点总览（{len(cases)} 个）</h2>
  <table class="data nav-table">
    <thead><tr><th>样品 · 引物</th>{"".join(f"<th>{esc(r)} 分型</th>" for r in runs)}<th>差异区域</th><th>根因类别</th></tr></thead>
    <tbody>{''.join(rows_html) or '<tr><td colspan="99" class="muted">没有长度不一致位点</td></tr>'}</tbody>
  </table>
</section>

{cases_html}

<footer>由 length-diff-case-analysis skill 生成 · 数据文件：{esc(os.path.basename(args.cases))}{(' · 分析文件：' + esc(os.path.basename(args.analysis))) if args.analysis else ''}</footer>
</main>
</body>
</html>
"""
    with open(args.out, "w", encoding="utf-8") as fh:
        fh.write(doc)
    print(f"已生成 HTML 报告: {args.out}")
    if missing_analysis:
        print("提醒：以下位点尚未填写人工分析: " + "、".join(missing_analysis))


if __name__ == "__main__":
    main()
