#!/usr/bin/env python3
"""Writes hla_add_20261218/index.html from the published files of this run and of hla_hlabank_20261030.
Run from the Tal repo root: python hla_add_20261218/make_page.py"""
import gzip
import html
import os
from collections import Counter

NEW, OLD = "hla_add_20261218", "hla_hlabank_20261030"


def verdicts(path):
    out = {}
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            out[p[0]] = (p[1], p[2], p[3], p[4])
    return out


def reason_class(v, r):
    if "same flank sequence at the same place" in r:
        return "not SINE: same flank sequence at the same place in 10 or more copies"
    if "flanks shared" in r:
        return "not SINE: flanks shared with another copy"
    if r.startswith("not assigned"):
        return "not SINE: not assigned to a subfamily"
    if "still shared at the expansion limit" in r:
        return "not SINE: subfamily flanks still shared at the expansion limit"
    if v == "grey" and ("masked" in r or "untestable" in r):
        return "grey: flanks masked (repeat) or untestable"
    if v == "grey":
        return "grey: subfamily flank test not possible"
    return "SINE" if v == "SINE" else "%s: %s" % (v, r)


def table_tsv(path, key=0, val=1):
    d = {}
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            d[p[key]] = p
    return head, d


def n(x):
    return "{:,}".format(x)


def tbl(head, rows, num_from=1):
    h = "".join("<th>%s</th>" % c for c in head)
    b = ""
    for r in rows:
        b += "<tr>" + "".join(("<td class='num'>%s</td>" if i >= num_from else "<td>%s</td>") % c for i, c in enumerate(r)) + "</tr>\n"
    return "<table class='tbl'><thead><tr>%s</tr></thead><tbody>\n%s</tbody></table>" % (h, b)


fam = {}
for line in open(os.path.join(NEW, "families.tsv"), encoding="utf-8"):
    p = line.rstrip("\n").split("\t")
    if len(p) >= 2:
        fam[p[0]] = p[1]
new = verdicts(os.path.join(NEW, "loci_verdict.tsv.gz"))
old = verdicts(os.path.join(OLD, "loci_verdict.tsv.gz"))
cnew = Counter(v[2] for v in new.values())
assigned = sum(1 for v in new.values() if v[1] == "assigned")

# per family
pf = {}
for sf, st, v, r in new.values():
    if st == "assigned":
        d = pf.setdefault(fam.get(sf, "?"), {"sf": set(), "n": 0, "SINE": 0, "grey": 0, "not_SINE": 0})
        d["sf"].add(sf); d["n"] += 1; d[v] += 1
fam_rows = [[f, n(len(d["sf"])), n(d["n"]), n(d["SINE"]), n(d["grey"]), n(d["not_SINE"])] for f, d in sorted(pf.items())]

cn = Counter(reason_class(v, r) for sf, st, v, r in new.values())
co = Counter(reason_class(v, r) for sf, st, v, r in old.values())
reason_rows = [[k, n(co[k]), n(cn[k])] for k in sorted(set(cn) | set(co))]

tr = Counter()
for cp, (sf, st, v, r) in new.items():
    if cp in old:
        a, b = reason_class(old[cp][2], old[cp][3]), reason_class(v, r)
        if a != b:
            tr[(a, b)] += 1
tr_rows = [[a, b, n(c)] for (a, b), c in tr.most_common(10)]
both = sum(1 for k in new if k in old)
only_old = sum(1 for k in old if k not in new)
only_new = sum(1 for k in new if k not in old)
same_place_to_grey = tr[("not SINE: same flank sequence at the same place in 10 or more copies", "grey: flanks masked (repeat) or untestable")]
same_place_to_sine = tr[("not SINE: same flank sequence at the same place in 10 or more copies", "SINE")]

_, sn = table_tsv(os.path.join(NEW, "summary.by_subfam.tsv"))
_, so = table_tsv(os.path.join(OLD, "summary.by_subfam.tsv"))
fn = {k: int(v[1]) for k, v in sn.items()}
fo = {k: int(v[1]) for k, v in so.items()}
firm_rows = []
for sf in sorted(set(fn) | set(fo), key=lambda s: -abs(fn.get(s, 0) - fo.get(s, 0))):
    a, b = fo.get(sf, 0), fn.get(sf, 0)
    if abs(b - a) >= 100 or (a > 0 and b == 0):
        firm_rows.append([sf, fam.get(sf, "-"), n(a), n(b), "{:+,}".format(b - a)])
zero = sorted(sf for sf in fo if fo[sf] > 0 and fn.get(sf, 0) == 0)
old_firm_zero = {cp for cp, v in old.items() if v[0] in zero and v[1] == "assigned"}
zero_status = Counter(new[cp][1] for cp in old_firm_zero if cp in new)
zero_absent = sum(1 for cp in old_firm_zero if cp not in new)

_, au = table_tsv(os.path.join(NEW, "consensus_audit", "summary.tsv"))
audit_head = ["consensus", "firm copies", "bank nt", "rebuilt nt", "mismatches", "gap columns", "result"]
ah, _ = table_tsv(os.path.join(NEW, "consensus_audit", "summary.tsv"))
ci = {c: i for i, c in enumerate(ah)}
res_col = next((c for c in ah if c.lower() in ("verdict", "status", "result", "call")), ah[-1])
audit_rows = [[k, v[ci["copies"]], v[ci["bank_bp"]], v[ci["rebuilt_bp_s1"]], v[ci["mismatches_s1"]], v[ci["gap_columns_s1"]], v[ci[res_col]]]
              for k, v in au.items() if v[ci[res_col]] not in ("MATCH",)]

nlen = {}
for path, key in ((os.path.join(NEW, "consensuses.clean.fa"), "new"), (os.path.join(OLD, "consensuses.clean.fa"), "old")):
    cur = None
    for line in open(path, encoding="utf-8"):
        if line.startswith(">"):
            cur = line[1:].strip()
        elif cur == "consensus_386seqs":
            nlen[key] = nlen.get(key, 0) + len(line.strip())

CSS = open(os.path.join(OLD, "consensuses.html"), encoding="utf-8").read().split("<style>")[1].split("</style>")[0]
CSS = CSS.replace("main { max-width:1100px; margin:0 auto; padding:28px 24px; }", "main { padding:28px 32px; }\np, li { max-width:120ch; }")

page = """<!doctype html>
<html lang="en"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Hipposideros larvatus — run of 2026-12-18</title>
<style>%(css)s</style>
</head><body>
<header><h1><i>Hipposideros larvatus</i> &mdash; SINE annotation, run of 2026-12-18</h1>
<div class="sub">SINEderella main 6d4798f &middot; 31 consensuses, consensus_386seqs rebuilt &middot; compared with the run of 2026-12-17</div></header>
<main>
<section class="card"><h2>What this run is</h2>
<p>The <i>Hipposideros larvatus</i> (hla) genome GCA_031876335.1, annotated for SINEs (short interspersed elements) with
SINEderella. The 31 consensuses are those of the 2026-12-17 run, except <b>consensus_386seqs</b>, which was rebuilt from 121
SubFam chunks of copies without the 11-nt insertion CTCTGAGCAGC (%(len_old)s nt before, %(len_new)s nt now).</p>
<p>The 2026-12-17 run was the starting point. SINEderella removed the old consensus_386seqs (<code>--exclude</code>) and added
the rebuilt one (<code>--add</code>); only copies hit by the new consensus were voted again. The flank scan, the verdicts,
the alignments and the report were then made by the workflow on current SINEderella main (6d4798f).</p>
<p><a class="btn" href="report.html">full report</a>
<a class="btn secondary" href="../hla_hlabank_20261030/report.html">run of 2026-12-17</a>
<a class="btn secondary" href="../hla_hlabank_20261030/consensus_comparisons.html">old and rebuilt consensus_386seqs, aligned</a>
<a class="btn secondary" href="loci_verdict.tsv.gz">verdict of every copy (loci_verdict.tsv.gz)</a></p>
</section>

<section class="card"><h2>Verdicts</h2>
<p>Every copy found in the genome gets one verdict (rules: SINEderella <code>docs/VERDICTS.md</code>): <b>SINE</b> = assigned
to a subfamily and both flanks unique; <b>grey</b> = the flanks could not be tested (masked as repeat, or at a contig end);
<b>not SINE</b> = flanks shared with other copies, or not assigned to a subfamily.</p>
%(totals)s
<p>Assigned copies per family:</p>
%(fam)s
</section>

<section class="card"><h2>Against the run of 2026-12-17</h2>
%(reasons)s
<p>Copies in both lists: %(both)s; only in the 2026-12-17 run: %(only_old)s; only in this run: %(only_new)s.
The largest changes for copies in both runs:</p>
%(tr)s
<p><b>Why.</b> Most of the difference comes from the flank test, not from the new consensus. Since 2026-11-01 SINEderella
masks repeats in the 5' flanks as well; the 2026-12-17 run was made with an older version that left 5' flanks unmasked.
The old run's rule "same flank sequence at the same place in 10 or more copies" therefore also counted repeat
sequence; in a sample of 20 such copies, most sat right next to another repeat (the end of an upstream element), and
in 20 copies of the largest group seen with unmasked 3' flanks, the head of a following SINE began 3-40 nt after the copy. With the repeat masked their flanks cannot be compared, so %(sp_grey)s of them are now grey, and
%(sp_sine)s whose remaining flank sequence is unique are SINE.</p>
</section>

<section class="card"><h2>Firm copies per subfamily</h2>
<p>Firm copies are copies assigned to one subfamily with a clear winner. Changes of 100 or more, and subfamilies that fell to 0:</p>
%(firm)s
<p>Of the %(nz)s firm copies the 2026-12-17 run gave to the subfamilies now at 0, %(zr)s are not assigned here
(rejected_low_bitscore: below the subfamily's bitscore bar) and %(za)s are not in this run's list. Not traced yet.</p>
</section>

<section class="card"><h2>Consensus rebuild check</h2>
<p>Each consensus rebuilt from its own copies and compared with the bank (<code>consensus_audit/summary.tsv</code>).
consensus_386seqs: %(c386)s. Consensuses whose rebuild differs:</p>
%(audit)s
</section>

<section class="card"><h2>Files</h2>
<table class="tbl"><tbody>
<tr><td><a href="report.html">report.html</a></td><td>full report with alignment links</td></tr>
<tr><td><a href="loci_verdict.tsv.gz">loci_verdict.tsv.gz</a>, <a href="flank_verdict.tsv">flank_verdict.tsv</a></td><td>verdict of every copy, and of every subfamily</td></tr>
<tr><td><a href="summary.by_subfam.tsv">summary.by_subfam.tsv</a>, <a href="assignment_stats.tsv">assignment_stats.tsv</a></td><td>copy numbers per consensus</td></tr>
<tr><td><a href="consensuses.clean.fa">consensuses.clean.fa</a>, <a href="families.tsv">families.tsv</a></td><td>the 31 consensuses and their families</td></tr>
<tr><td><a href="manifest.txt">manifest.txt</a>, <a href="pipeline_stages.txt">pipeline_stages.txt</a></td><td>command, code version, tool versions; stage times</td></tr>
<tr><td><a href="README.md">README.md</a></td><td>server paths and notes</td></tr>
</tbody></table>
<p style="color:var(--muted);font-size:.85rem">Every number on this page is read by <code>make_page.py</code> (in this folder) from the files of
this run and of <code>../hla_hlabank_20261030/</code>. Server run: therioserver
<code>/home/toki/rhin/rerun_main_20261218/addrun/run_add_20261218_121526</code>.</p>
</section>
</main></body></html>
""" % dict(
    css=CSS, len_old=nlen.get("old"), len_new=nlen.get("new"),
    totals=tbl(["", "copies"], [["copies in the list", n(len(new))], ["assigned to a subfamily", n(assigned)],
                                ["SINE", n(cnew["SINE"])], ["grey", n(cnew["grey"])], ["not SINE", n(cnew["not_SINE"])]]),
    fam=tbl(["family", "subfamilies with copies", "assigned", "SINE", "grey", "not SINE"], fam_rows),
    reasons=tbl(["verdict and reason", "2026-12-17", "this run"], reason_rows),
    both=n(both), only_old=n(only_old), only_new=n(only_new),
    tr=tbl(["2026-12-17", "this run", "copies"], tr_rows, num_from=2),
    sp_grey=n(same_place_to_grey), sp_sine=n(same_place_to_sine),
    firm=tbl(["subfamily", "family", "2026-12-17", "this run", "change"], firm_rows, num_from=2),
    nz=n(len(old_firm_zero)), zr=n(zero_status.get("rejected_low_bitscore", 0)), za=n(zero_absent),
    c386="%s bp rebuilt against %s in the bank, %s mismatches" % (au["consensus_386seqs"][ci["rebuilt_bp_s1"]], au["consensus_386seqs"][ci["bank_bp"]], au["consensus_386seqs"][ci["mismatches_s1"]]),
    audit=tbl(audit_head, audit_rows),
)
with open(os.path.join(NEW, "index.html"), "w", encoding="utf-8", newline="\n") as fo_:
    fo_.write(page)
print("wrote", os.path.join(NEW, "index.html"))
