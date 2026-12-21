#!/usr/bin/env python3
"""Writes leporinus_f1_20261221/index.html from the files in this folder.
Run from the Tal repo root: python leporinus_f1_20261221/make_page.py"""
import html
import os
from urllib.parse import quote

D = "leporinus_f1_20261221"
RAW = "https://raw.githubusercontent.com/Toki-bio/Tal/main/"
VIEW = "https://toki-bio.github.io/MSA-viewer/?url="
HAPS = [("lfr", "<i>Leporinus friderici</i> (paternal haplotype, GCA_062087848.1)"),
        ("mma", "<i>Megaleporinus macrocephalus</i> (maternal haplotype, GCA_062087850.1)")]


def tsv(path):
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def fasta(path):
    out, name = {}, None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = ""
            elif name:
                out[name] += line
    return out


def nrows(path):
    with open(path, encoding="utf-8") as fh:
        return sum(1 for l in fh if l.startswith(">"))


def view(rel, title):
    return VIEW + quote(RAW + D + "/" + rel, safe="") + "&amp;title=" + quote(title)


def btn(rel, label, title, cls=""):
    if not os.path.exists(os.path.join(D, rel)):
        return ""
    return '<a class="btn %s" href="%s">%s</a>' % (cls, view(rel, title), label)


def esc(s):
    return html.escape(s)


old = {r["subfam"]: r for r in tsv(os.path.join(D, "refine/fish18_lfr_summary.by_subfam.tsv"))}
new = {h: {r["subfam"]: r for r in tsv(os.path.join(D, h, "summary.by_subfam.tsv"))} for h, _ in HAPS}
trim = tsv(os.path.join(D, "refine/trim_summary.tsv"))
conse = {r["family"]: r for r in tsv(os.path.join(D, "refine/refine_summary.tsv"))}
bank = fasta(os.path.join(D, "refine/bank16.fa"))
refined = [n for n in bank if n.endswith("_lfr")]


def firm_sum(rows):
    return sum(int(r["firm_assigned"]) for r in rows.values())


def soft_sum(rows):
    return sum(int(r["soft_assigned"]) for r in rows.values())


# per-family table, both haplotypes
fam_names = sorted({n for h, _ in HAPS for n, r in new[h].items() if int(r["firm_assigned"]) > 0},
                   key=lambda n: -int(new["lfr"].get(n, {"firm_assigned": "0"})["firm_assigned"]))
rows = []
for n in fam_names:
    cells = ["<td>%s%s</td>" % (esc(n), "" if n in refined else ' <span class="tag tag-no">not refined</span>')]
    for h, _ in HAPS:
        r = new[h].get(n)
        if r is None:
            cells.append('<td class="num">0</td><td class="num">0</td><td class="num">.</td><td class="num">.</td><td></td>')
            continue
        al = "".join([btn("%s/alignments/%s_%s_top100.aln.fa" % (h, h, n), "top100", "%s %s top100" % (h, n)),
                      btn("%s/alignments/%s_%s_rand100.aln.fa" % (h, h, n), "rand100", "%s %s rand100" % (h, n), "secondary"),
                      btn("%s/alignments/%s_%s_subfam.aln.fa" % (h, h, n), "subfam", "%s %s subfam" % (h, n), "green")])
        cells.append('<td class="num">%s</td><td class="num">%s</td><td class="num">%s</td><td class="num">%s</td><td>%s</td>'
                     % (format(int(r["firm_assigned"]), ","), format(int(r["soft_assigned"]), ","), r["leak_pct"],
                        r["sim_median"], al))
    rows.append("<tr>%s</tr>" % "".join(cells))
fam_table = "\n".join(rows)

# refinement table
ref_rows = []
for t in trim:
    f = t["family"]
    kept = (f + "_lfr") in bank
    o = old.get(f, {})
    ref_rows.append(
        "<tr><td>%s</td><td class=\"num\">%s</td><td class=\"num\">%s</td><td class=\"num\">%s</td><td class=\"num\">%s</td>"
        "<td class=\"num\">%s</td><td>%s</td><td>%s</td></tr>" % (
            esc(f), format(int(o.get("firm_assigned", "0")), ","), conse[f]["copies"], t["old_len"], conse[f]["new_len"],
            t["conse_len_in_span"],
            '<span class="tag tag-ok">in bank16</span>' if kept else '<span class="tag tag-no">dropped (duplicate)</span>',
            btn("refine/%s.plate_with_conse35.aln.fa" % f, "plate + conse35", "lfr %s top100 with conse35 row" % f)))
ref_table = "\n".join(ref_rows)

old_firm = firm_sum(old)
n_old = len(fasta(os.path.join(D, "refine/fish18.fa")))
hap_cards = []
for h, label in HAPS:
    hap_cards.append(
        '<div class="sp-card"><h3>%s</h3><div class="sci">%s</div>'
        '<p>Firm copies %s, soft %s (bank16, 16 consensuses).</p>'
        '<div class="actions"><a class="btn" href="%s/report.html">full report</a>'
        '<a class="btn secondary" href="https://github.com/Toki-bio/Tal/tree/main/%s/%s">files</a></div></div>'
        % (h, label, format(firm_sum(new[h]), ","), format(soft_sum(new[h]), ","), h, D, h))

page = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Leporinus F1 hybrid: SINEs in both haplotypes</title>
<style>
:root { --fg:#222; --bg:#f5f6f8; --card:#fff; --accent:#4C72B0; --muted:#666; --border:#e2e2e2; }
* { box-sizing: border-box; }
body { font-family: -apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; background:var(--bg); color:var(--fg); margin:0; padding:0; }
header { background: linear-gradient(135deg, #2c3e50, #4C72B0); color:#fff; padding:28px 36px; }
header h1 { margin:0 0 6px 0; font-size:1.7rem; }
header .sub { opacity:.85; font-size:.95rem; }
main { padding:28px 32px; }
p, li { max-width:120ch; }
section.card { background:var(--card); border:1px solid var(--border); border-radius:8px; padding:20px 24px; margin:18px 0; box-shadow:0 1px 3px rgba(0,0,0,0.05); }
section.card h2 { margin-top:0; font-size:1.1rem; color:#2c3e50; border-bottom:1px solid var(--border); padding-bottom:8px; }
.card { overflow-x:auto; }
.tbl { border-collapse:collapse; width:100%%; font-size:.88rem; margin:8px 0; }
.tbl th,.tbl td { border:1px solid var(--border); padding:6px 10px; text-align:left; }
.tbl th { background:#f0f3f7; }
.tbl tbody tr:nth-child(even) { background:#fafbfd; }
.tbl td.num { font-variant-numeric:tabular-nums; text-align:right; }
.tag { display:inline-block; border-radius:3px; padding:1px 6px; font-size:.78rem; font-weight:600; }
.tag-ok { background:#d4edda; color:#155724; }
.tag-no { background:#f0f0f0; color:#777; }
a.btn { display:inline-block; background:var(--accent); color:#fff; padding:4px 12px; border-radius:4px; font-size:.84rem; text-decoration:none; margin:2px 2px 2px 0; }
a.btn:hover { background:#2c3e50; }
a.btn.secondary { background:#6c757d; }
a.btn.green { background:#28a745; }
a { color:var(--accent); }
.species-grid { display:grid; gap:16px; grid-template-columns: repeat(auto-fit, minmax(320px,1fr)); }
.sp-card { border:1px solid var(--border); border-radius:7px; padding:14px 16px; background:#fff; }
.sp-card h3 { margin:0 0 4px; font-size:1rem; color:#2c3e50; }
.sp-card .sci { color:var(--muted); font-size:.88rem; }
.sp-card .actions { margin-top:10px; }
</style></head><body>
<header><h1><i>Leporinus</i> F1 hybrid: SINEs in both haplotypes</h1>
<div class="sub"><i>Megaleporinus macrocephalus</i> &times; <i>Leporinus friderici</i>, two haplotype assemblies of one F1 fish.
SINEs (short interspersed nuclear elements) found with SINEderella (Toki-bio/SINEderella main 832de02) with fish SINE consensuses refined on this genome. 2026-12-21.</div></header>
<main>
<section class="card"><h2>Haplotypes</h2><div class="species-grid">%(hap_cards)s</div></section>

<section class="card"><h2>What was done</h2>
<ol>
<li>Bank: %(n_old)s bony-fish SINE consensuses from SINEBase (SB_ names; SINEBase bank v2.2, KIT, 95 %% non-redundant). No characiform SINE is in that bank.</li>
<li>First SINEderella run on <i>L. friderici</i> with that bank: %(old_firm)s firm copies (copies whose best consensus won all 10 votes and passed the score threshold).</li>
<li>Refinement, the owner's rule: per family the 100 highest-scoring copies (SINEderella step8a plate, copies with the verdict SINE only), consensus once with <code>conse</code> at 35 %% of the copies. Families with fewer than 3 copies were not refined.</li>
<li>Ends: the 35 %% consensus ran into the flanks, because <i>L. friderici</i> DNA is 59.4 %% AT and A or T alone passes 35 %%. Cut at the span of step8a's extended consensus row (owner's choice). In this run that row had the length and position of the old consensus in all 7 families, so the cut equals the old consensus span.</li>
<li>The 7 refined consensuses fell into two groups: AC1 with DANA (98.2 %% identical over 228 bp) and AFC, AFC-3, AvaIII, HpaI, UnaSINE1 (88-94 %% to each other). AFC-3 (100 %% identical to AFC) and AvaIII (99.3 %% to UnaSINE1) were dropped. bank16 = %(n_refined)s refined consensuses (names ending _lfr) plus the %(n_unref)s originals that were not refined.</li>
<li>bank16 on both haplotypes; plates and reports with SINEderella publish_run.sh.</li>
</ol>
<p>The _lfr names keep the SINEBase label of the consensus each one was refined from; after refinement they describe <i>Leporinus</i> elements, not the elements of the species the labels come from.</p>
</section>

<section class="card"><h2>Families, both haplotypes (bank16)</h2>
<p>Firm = all 10 votes for this consensus and score above its threshold; soft = not firm, best search hit was this consensus; leak = %% of firm copies whose runner-up consensus scores at least 0.90 of the best; sim median = median of copy score / consensus self score.
Alignments open in ViewAlign: top100 = 100 highest-scoring copies with flanks, rand100 = 100 random copies, subfam = SubFam chunk consensuses.</p>
<table class="tbl"><thead>
<tr><th rowspan="2">consensus</th><th colspan="5"><i>L. friderici</i> (lfr)</th><th colspan="5"><i>M. macrocephalus</i> (mma)</th></tr>
<tr><th>firm</th><th>soft</th><th>leak %%</th><th>sim median</th><th>alignments</th><th>firm</th><th>soft</th><th>leak %%</th><th>sim median</th><th>alignments</th></tr>
</thead><tbody>
%(fam_table)s
</tbody></table>
</section>

<section class="card"><h2>Refinement, per family (<i>L. friderici</i>, first run)</h2>
<p>Firm copies in the first run, copies in the plate, consensus length before, after <code>conse</code> 35 %%, and after the cut. The plate files hold the conse35 row (row 1), the step8a extended row, the original consensus and the copies.</p>
<table class="tbl"><thead><tr><th>SINEBase consensus</th><th>firm, first run</th><th>plate copies</th><th>old length</th><th>conse35 length</th><th>after cut</th><th>bank16</th><th>alignment</th></tr></thead>
<tbody>
%(ref_table)s
</tbody></table>
</section>

<section class="card"><h2>Files</h2>
<ul>
<li><code>lfr/</code>, <code>mma/</code>: report.html, summary.by_subfam.tsv, assignment_stats.tsv, consensuses.clean.fa (bank as run), manifest.txt (tools, command), alignments/; RUN_PATH.txt = run folder on KIT.</li>
<li><code>refine/</code>: fish18.fa (first bank), bank16.fa, refined.fa (conse35, uncut), refined_trim.fa (cut), refine_summary.tsv, trim_summary.tsv, the plates with the conse35 row, the first-run summary, and the run scripts.</li>
<li>Notes: <code>C:\\work\\Raks_COI\\research_notes\\conjectures_2026-12-21\\README.md</code>. Page built by make_page.py in this folder.</li>
</ul></section>
</main></body></html>
""" % dict(hap_cards="".join(hap_cards), n_old=n_old, old_firm=format(old_firm, ","),
           n_refined=len(refined), n_unref=len(bank) - len(refined), fam_table=fam_table, ref_table=ref_table)

with open(os.path.join(D, "index.html"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write(page)
print("wrote", os.path.join(D, "index.html"))
