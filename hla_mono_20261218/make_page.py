#!/usr/bin/env python3
"""Writes hla_mono_20261218/index.html from the published files of this run and of hla_add_20261218.
Run from the Tal repo root: python hla_mono_20261218/make_page.py"""
import gzip
import os
from collections import Counter
from urllib.parse import quote

NEW, OLD = "hla_mono_20261218", "hla_add_20261218"
MONO, C11 = "consensus_8seqs_mono", "r1_r2_r3_r3_C11"
RAW = "https://raw.githubusercontent.com/Toki-bio/Tal/main/"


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


def table_tsv(path):
    d = {}
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            d[p[0]] = p
    return {c: i for i, c in enumerate(head)}, d


def fasta_len(path):
    L, cur = {}, None
    for line in open(path, encoding="utf-8"):
        if line.startswith(">"):
            cur = line[1:].split()[0]
            L[cur] = 0
        else:
            L[cur] += len(line.strip())
    return L


def n(x):
    return "{:,}".format(x)


def tbl(head, rows, num_from=1):
    h = "".join("<th>%s</th>" % c for c in head)
    b = ""
    for r in rows:
        b += "<tr>" + "".join(("<td class='num'>%s</td>" if i >= num_from else "<td>%s</td>") % c for i, c in enumerate(r)) + "</tr>\n"
    return "<table class='tbl'><thead><tr>%s</tr></thead><tbody>\n%s</tbody></table>" % (h, b)


def viewer(path, title):
    return "https://toki-bio.github.io/MSA-viewer/?url=%s&amp;title=%s" % (quote(RAW + path, safe=""), quote(title))


fam = {}
for line in open(os.path.join(NEW, "families.tsv"), encoding="utf-8"):
    p = line.rstrip("\n").split("\t")
    if len(p) >= 2:
        fam[p[0]] = p[1]
new = verdicts(os.path.join(NEW, "loci_verdict.tsv.gz"))
old = verdicts(os.path.join(OLD, "loci_verdict.tsv.gz"))
cnew = Counter(v[2] for v in new.values())
assigned = sum(1 for v in new.values() if v[1] == "assigned")
nlen = fasta_len(os.path.join(NEW, "consensuses.clean.fa"))

pf = {}
for sf, st, v, r in new.values():
    if st == "assigned":
        d = pf.setdefault(fam.get(sf, "?"), {"sf": set(), "n": 0, "SINE": 0, "grey": 0, "not_SINE": 0})
        d["sf"].add(sf); d["n"] += 1; d[v] += 1
fam_rows = [[f, n(len(d["sf"])), n(d["n"]), n(d["SINE"]), n(d["grey"]), n(d["not_SINE"])] for f, d in sorted(pf.items())]

cn = Counter(reason_class(v, r) for sf, st, v, r in new.values())
co = Counter(reason_class(v, r) for sf, st, v, r in old.values())
reason_rows = [[k, n(co[k]), n(cn[k]), "{:+,}".format(cn[k] - co[k])] for k in sorted(set(cn) | set(co))]

tr = Counter()
for cp, (sf, st, v, r) in new.items():
    if cp in old:
        a, b = reason_class(old[cp][2], old[cp][3]), reason_class(v, r)
        if a != b:
            tr[(a, b)] += 1
tr_rows = [[a, b, n(c)] for (a, b), c in tr.most_common(8)]
both = sum(1 for k in new if k in old)
only_old = sum(1 for k in old if k not in new)
only_new = sum(1 for k in new if k not in old)
sf_moves = Counter((old[cp][0], sf) for cp, (sf, st, v, r) in new.items()
                   if cp in old and old[cp][1] == "assigned" and st == "assigned" and old[cp][0] != sf)
mono_from = Counter((old[cp][0] if old[cp][1] == "assigned" else "%s (%s)" % (old[cp][0], old[cp][1]))
                    if cp in old else "(not in the 2026-12-18 list)"
                    for cp, (sf, st, v, r) in new.items() if sf == MONO and st == "assigned")
mono_from_rows = [[k, n(c)] for k, c in mono_from.most_common()]

si, sn = table_tsv(os.path.join(NEW, "summary.by_subfam.tsv"))
_, so = table_tsv(os.path.join(OLD, "summary.by_subfam.tsv"))
fn = {k: int(v[1]) for k, v in sn.items()}
fo = {k: int(v[1]) for k, v in so.items()}
firm_rows = []
for sf in sorted(set(fn) | set(fo), key=lambda s: -abs(fn.get(s, 0) - fo.get(s, 0))):
    a, b = fo.get(sf, 0), fn.get(sf, 0)
    if abs(b - a) >= 30 or (a > 0 and b == 0) or (a == 0 and b > 0):
        firm_rows.append([sf, fam.get(sf, "-"), n(a), n(b), "{:+,}".format(b - a)])

fi, fv = table_tsv(os.path.join(NEW, "flank_verdict.tsv"))
ai, au = table_tsv(os.path.join(NEW, "consensus_audit", "summary.tsv"))


def sf_row(sf):
    s, f, a = sn[sf], fv[sf], au.get(sf)
    return [sf, n(nlen[sf]), n(fo.get(sf, 0)), s[si["firm_assigned"]], s[si["soft_assigned"]], s[si["leak_pct"]] + " %",
            s[si["sim_median"]], "%s SINE / %s grey / %s not SINE" % (f[fi["sine"]], f[fi["grey"]], f[fi["not_sine"]]),
            f[fi["verdict"]], a[ai["verdict"]] if a else "-"]


sub_head = ["subfamily", "consensus nt", "firm 2026-12-18", "firm", "soft", "leak", "similarity median", "firm copies",
            "flank verdict", "rebuild check"]
m = au[MONO]
mono_audit = "%s nt rebuilt from its %s firm copies against %s nt in the bank, %s mismatches, %s gap columns" % (
    m[ai["rebuilt_bp_s1"]], m[ai["copies"]], m[ai["bank_bp"]], m[ai["mismatches_s1"]], m[ai["gap_columns_s1"]])
audit_rows = [[k, v[ai["copies"]], v[ai["bank_bp"]], v[ai["rebuilt_bp_s1"]], v[ai["mismatches_s1"]], v[ai["gap_columns_s1"]], v[ai["verdict"]]]
              for k, v in au.items() if v[ai["verdict"]] != "MATCH"]

aln = {k: viewer("%s/alignments/hla_%s_%s.aln.fa" % (NEW, MONO, k), "hla %s %s" % (MONO, k)) for k in ("top100", "rand100")}
aln["search"] = viewer("%s/mono_check/hla_consensus_8seqs_mono_top100_search.aln.fa" % OLD,
                       "hla consensus_8seqs_mono top100 search hits")

CSS = open(os.path.join("hla_hlabank_20261030", "consensuses.html"), encoding="utf-8").read().split("<style>")[1].split("</style>")[0]
CSS = CSS.replace("main { max-width:1100px; margin:0 auto; padding:28px 24px; }", "main { padding:28px 32px; }\np, li { max-width:120ch; }")

page = """<!doctype html>
<html lang="en"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Hipposideros larvatus — run of 2026-12-18 with the C11 monomer</title>
<style>%(css)s</style>
</head><body>
<header><h1><i>Hipposideros larvatus</i> &mdash; SINE annotation, run of 2026-12-18 with the C11 monomer</h1>
<div class="sub">SINEderella main 6d4798f &middot; %(nbank)s consensuses, %(mono)s added &middot; compared with the run of 2026-12-18 without it</div></header>
<main>
<section class="card"><h2>What this run is</h2>
<p>The <i>Hipposideros larvatus</i> (hla) genome GCA_031876335.1, annotated for SINEs (short interspersed elements) with
SINEderella. The consensus <b>%(c11)s</b> is a trimer of %(c11len)s nt (three tRNA-derived units in a row). Nine of its ten firm
copies in the run of 2026-12-18 were single units of 157&ndash;300 nt, so most of the consensus, the left part included,
had no counterpart in them. A monomer consensus, <b>%(mono)s</b> (%(monolen)s nt), was built with
<code>sine_consensus.sh</code> from 8 of those copies and added to the bank with <code>SINEderella --add</code>; only copies hit
by the new consensus were voted again. The flank scan, the verdicts, the alignments and the report were then made by the
workflow on SINEderella main 6d4798f.</p>
<p><a class="btn" href="report.html">full report</a>
<a class="btn secondary" href="../hla_add_20261218/index.html">run of 2026-12-18 without the monomer</a>
<a class="btn secondary" href="loci_verdict.tsv.gz">verdict of every copy (loci_verdict.tsv.gz)</a></p>
</section>

<section class="card"><h2>The new subfamily and C11</h2>
%(subtab)s
<p>Alignments: <a href="%(a_top)s">%(mono)s, top 100 assigned copies</a> &middot;
<a href="%(a_rand)s">%(mono)s, 100 random assigned copies</a> &middot;
<a href="%(a_search)s">%(mono)s, top 100 search hits by bitscore</a> &middot;
<a href="%(a_c11)s">%(c11)s, its remaining copies</a>.</p>
<p>Rebuild check of %(mono)s (<code>consensus_audit/summary.tsv</code>): %(mono_audit)s.</p>
<p>Where the %(mono_n)s firm copies of %(mono)s were in the run of 2026-12-18:</p>
%(mono_from)s
</section>

<section class="card"><h2>Verdicts</h2>
<p>Every copy found in the genome gets one verdict (rules: SINEderella <code>docs/VERDICTS.md</code>): <b>SINE</b> = assigned
to a subfamily and both flanks unique; <b>grey</b> = the flanks could not be tested (masked as repeat, or at a contig end);
<b>not SINE</b> = flanks shared with other copies, or not assigned to a subfamily.</p>
%(totals)s
<p>Assigned copies per family:</p>
%(fam)s
</section>

<section class="card"><h2>Against the run of 2026-12-18 without the monomer</h2>
%(reasons)s
<p>Copies in both lists: %(both)s; only in the earlier run: %(only_old)s; only in this run: %(only_new)s. The --add step rebuilds
the merged copy intervals from all searches, so some copy boundaries shift and appear as &ldquo;only in&rdquo; one list.
Copies in both lists that are assigned in both runs and changed subfamily: %(moves)s. The largest verdict changes for copies in both runs:</p>
%(tr)s
</section>

<section class="card"><h2>Firm copies per subfamily</h2>
<p>Firm copies are copies assigned to one subfamily with a clear winner. Changes of 30 or more, and new subfamilies:</p>
%(firm)s
</section>

<section class="card"><h2>Consensus rebuild check</h2>
<p>Each consensus rebuilt from its own copies and compared with the bank (<code>consensus_audit/summary.tsv</code>). Consensuses
whose rebuild differs or that were not rebuilt:</p>
%(audit)s
</section>

<section class="card"><h2>Files</h2>
<table class="tbl"><tbody>
<tr><td><a href="report.html">report.html</a></td><td>full report with alignment links</td></tr>
<tr><td><a href="loci_verdict.tsv.gz">loci_verdict.tsv.gz</a>, <a href="flank_verdict.tsv">flank_verdict.tsv</a></td><td>verdict of every copy, and of every subfamily</td></tr>
<tr><td><a href="summary.by_subfam.tsv">summary.by_subfam.tsv</a>, <a href="assignment_stats.tsv">assignment_stats.tsv</a></td><td>copy numbers per consensus</td></tr>
<tr><td><a href="consensuses.clean.fa">consensuses.clean.fa</a>, <a href="families.tsv">families.tsv</a></td><td>the %(nbank)s consensuses and their families</td></tr>
<tr><td><a href="manifest.txt">manifest.txt</a>, <a href="pipeline_stages.txt">pipeline_stages.txt</a></td><td>command, code version, tool versions; stage times</td></tr>
<tr><td><a href="README.md">README.md</a></td><td>server paths and notes</td></tr>
</tbody></table>
<p style="color:var(--muted);font-size:.85rem">Every number on this page is read by <code>make_page.py</code> (in this folder) from the files of
this run and of <code>../hla_add_20261218/</code>. Server run: therioserver
<code>/home/toki/rhin/rerun_main_20261218/addrun/run_add_20261218_205622</code>.</p>
</section>
</main></body></html>
""" % dict(
    css=CSS, nbank=len(nlen), mono=MONO, c11=C11, monolen=nlen[MONO], c11len=nlen[C11],
    subtab=tbl(sub_head, [sf_row(MONO), sf_row(C11)]),
    a_top=aln["top100"], a_rand=aln["rand100"],
    a_search=aln["search"], a_c11=viewer("%s/alignments/hla_%s_top100.aln.fa" % (NEW, C11), "hla %s top100" % C11),
    mono_audit=mono_audit, mono_n=n(sum(mono_from.values())),
    mono_from=tbl(["subfamily or status in the earlier run", "copies"], mono_from_rows),
    totals=tbl(["", "copies"], [["copies in the list", n(len(new))], ["assigned to a subfamily", n(assigned)],
                                ["SINE", n(cnew["SINE"])], ["grey", n(cnew["grey"])], ["not SINE", n(cnew["not_SINE"])]]),
    fam=tbl(["family", "subfamilies with copies", "assigned", "SINE", "grey", "not SINE"], fam_rows),
    reasons=tbl(["verdict and reason", "2026-12-18", "this run", "change"], reason_rows),
    both=n(both), only_old=n(only_old), only_new=n(only_new), moves=n(sum(sf_moves.values())),
    tr=tbl(["2026-12-18", "this run", "copies"], tr_rows, num_from=2),
    firm=tbl(["subfamily", "family", "2026-12-18", "this run", "change"], firm_rows, num_from=2),
    audit=tbl(["consensus", "firm copies", "bank nt", "rebuilt nt", "mismatches", "gap columns", "result"], audit_rows),
)
with open(os.path.join(NEW, "index.html"), "w", encoding="utf-8", newline="\n") as fo_:
    fo_.write(page)
print("wrote", os.path.join(NEW, "index.html"))
print("mono_from", mono_from.most_common())
print("moves top", sf_moves.most_common(8))
