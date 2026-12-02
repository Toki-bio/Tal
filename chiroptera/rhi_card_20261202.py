"""Insert the rhi card (Rhinolophus hipposideros, both haplotypes) into chiroptera.html right after the rfe card.
Numbers are read from the published files: loci_verdict.tsv.gz, families.tsv, summary.by_subfam.tsv (MEG total_assigned and
sim_median, as on the rfe card). Refuses to run twice (stops if an rhi card is already there)."""
import collections, csv, gzip, os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
H = os.path.join(ROOT, "chiroptera.html")


def stats(run):
    d = os.path.join(ROOT, run)
    fam_of = dict(l.rstrip("\n").split("\t")[:2] for l in open(os.path.join(d, "families.tsv"), encoding="utf-8") if "\t" in l)
    t, fam = collections.Counter(), collections.Counter()
    for r in csv.DictReader(gzip.open(os.path.join(d, "loci_verdict.tsv.gz"), "rt", encoding="utf-8"), delimiter="\t"):
        t["n"] += 1; t[r["verdict"]] += 1
        if r["assignment_status"] == "assigned":
            fam[fam_of.get(r["subfamily"], "?")] += 1
    meg = {}
    for r in csv.DictReader(open(os.path.join(d, "summary.by_subfam.tsv"), encoding="utf-8"), delimiter="\t"):
        if r["subfam"].startswith("MEG-"):
            meg[r["subfam"][4:]] = (int(r["total_assigned"]), float(r["sim_median"]))
    return t, fam, meg


html = open(H, encoding="utf-8").read()
if "rhi_final_20261202/report.html" in html:
    raise SystemExit("rhi card already present")
anchor = '<a class="btn secondary" href="rfe_main_20261026/report.html">previous run (rsi bank, 2026-10-26)</a>\n      </div>\n    </div>\n'
assert html.count(anchor) == 1, "rfe card end not found exactly once"
lines = []
for run, hap, acc in (("rhi_final_20261202", "hap1", "GCA_964194185.1"), ("rhi2_final_20261202", "hap2", "GCA_964194215.2")):
    t, fam, meg = stats(run)
    m = " &middot; ".join(f"{k} {meg[k][0]:,} sim {meg[k][1]:.2f}" for k in ("RL", "RS", "T2", "TR") if k in meg)
    lines.append((run, hap, acc, t, fam, m))
c = ['', '    <div class="sp-card">', '      <h3>rhi <span class="tag tag-ok">full report</span></h3>',
     '      <div class="sci">Rhinolophus hipposideros &mdash; Rhinolophidae</div>',
     '      <div style="font-size:.82rem;color:var(--muted);margin-top:4px;">DToL assembly mRhiHip2, both haplotypes (mitogenome removed); '
     'run identical to rsi final (main f2457a8, rsi bank bank21_nor1)</div>']
for run, hap, acc, t, fam, m in lines:
    c.append(f'      <div style="font-size:.82rem;color:var(--muted);margin-top:4px;">{hap} '
             f'<a href="https://www.ncbi.nlm.nih.gov/datasets/genome/{acc}/" target="_blank">{acc}</a>: Rhin {fam["Rhin"]:,} &middot; '
             f'MEG {fam["MEG"]:,} assigned copies &middot; {t["n"]:,} copies: SINE loci {t["SINE"]:,} &middot; grey {t["grey"]:,} '
             f'&middot; not SINE {t["not_SINE"]:,}</div>')
    c.append(f'      <div style="font-size:.82rem;color:var(--muted);margin-top:4px;">{hap} MEG {m}</div>')
c.append('      <div class="actions">')
for run, hap, acc, t, fam, m in lines:
    c.append(f'        <a class="btn" href="{run}/report.html"><i>Rhinolophus hipposideros</i> {hap} &mdash; final run, main f2457a8 (2026-12-02)</a>')
for run, hap, acc, t, fam, m in lines:
    c.append(f'        <a class="btn secondary" href="{run}/trna_plates/index.html">{hap} tRNA plates</a>')
    c.append(f'        <a class="btn secondary" href="https://github.com/Toki-bio/Tal/blob/main/{run}/README.md">{hap} README (counts, partial copies)</a>')
c += ['      </div>', '    </div>', '']
html = html.replace(anchor, anchor + "\n".join(c), 1)
open(H, "w", encoding="utf-8", newline="").write(html)
print("\n".join(c))
