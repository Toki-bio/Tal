#!/usr/bin/env python3
"""Build hedgehogs.html (Erinaceidae subpage of the Tal site) from the result files in eri/.

Inputs (all in the repo; their server origin is written on the page):
  eri/satellites/multi5.tsv               TRF arrays, period 150-700, >= 5 copies, holding e1-4/e2-2 hits
  eri/satellites/best_e2.tsv              best SINE consensus per array unit (ssearch36, unit doubled)
  eri/satellites/cross_species_centroids.fa  satpipe stage-8 centroids (clusters 0,1 = placeholders)
  eri/atelerix/bank11_eeu.fa              consensus bank for the re-run
  eri/satellites/mask_summary.tsv         (optional) numbers of the finished mask run
Run from the repo root:  python eri/scripts/build_hedgehogs_page.py
"""
import html, os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
S = os.path.join(ROOT, "eri", "satellites")


def read_tsv(p):
    with open(p, encoding="utf-8") as f:
        return [l.rstrip("\n").split("\t") for l in f if l.strip()]


def fasta_names(p):
    with open(p, encoding="utf-8") as f:
        return [l[1:].strip() for l in f if l.startswith(">")]


arrays = read_tsv(os.path.join(S, "multi5.tsv"))
best = {}
for r in read_tsv(os.path.join(S, "best_e2.tsv")):
    best[r[0].split("|n=")[0]] = r  # key: chrom:start-end|p=period
cents = fasta_names(os.path.join(S, "cross_species_centroids.fa"))
bank11 = fasta_names(os.path.join(ROOT, "eri", "atelerix", "bank11_eeu.fa"))
aln_names = fasta_names(os.path.join(ROOT, "eri", "alignments_pending", "eeu_e14e22_sat_units.aln.fa"))
aln_units = sum(1 for n in aln_names if n.startswith(("NC_", "NW_")))
aln_cons = len(aln_names) - aln_units
B11 = os.path.join(ROOT, "eri", "runs", "eeu_bank11")
stats11 = [r for r in read_tsv(os.path.join(B11, "assignment_stats.tsv")) if r[0] != "Subfamily"]
verd = {}
for sf, v, n in (r for r in read_tsv(os.path.join(B11, "verdict_summary.tsv")) if r[0] != "subfamily"):
    verd.setdefault(sf, {})[v] = int(n)
kindA = read_tsv(os.path.join(B11, "satellites", "loci.kindA.bed"))[1:]
tot = {v: sum(d.get(v, 0) for d in verd.values()) for v in ("SINE", "grey", "not_SINE")}
b11_rows = "".join(
    f"<tr><td>{sf}</td><td class=num>{int(n):,}</td><td class=num>{verd.get(sf,{}).get('SINE',0):,}</td>"
    f"<td class=num>{verd.get(sf,{}).get('grey',0):,}</td><td class=num>{verd.get(sf,{}).get('not_SINE',0):,}</td></tr>"
    for sf, n, *_ in stats11)
mask_p = os.path.join(S, "mask_summary.tsv")
mask = dict((r[0], r[1]) for r in read_tsv(mask_p)) if os.path.exists(mask_p) else None

# merged array regions (bp) from multi5.tsv
iv = sorted((r[0], int(r[1]), int(r[2])) for r in arrays)
merged = []
for c, s, e in iv:
    if merged and merged[-1][0] == c and s <= merged[-1][2]:
        merged[-1][2] = max(merged[-1][2], e)
    else:
        merged.append([c, s, e])
merged_bp = sum(e - s for _, s, e in merged)

rows = []
for r in sorted(arrays, key=lambda r: (-(int(r[2]) - int(r[1])))):
    chrom, s0, e, name, per, cop, ident, unit, nhit = r[:9]
    loc = f"{chrom}:{int(s0)+1:,}-{int(e):,}"
    key = name.split("|n=")[0]
    b = best.get(key)
    bs = f"{b[1]} {float(b[2]):.1f}&nbsp;% over {b[3]} bp" if b else '<span class="muted">no e2 hit at E&nbsp;&le;&nbsp;1e-5</span>'
    rows.append(
        f"<tr><td>{loc}</td><td class=num>{int(e)-int(s0):,}</td><td class=num>{per}</td>"
        f"<td class=num>{cop}</td><td class=num>{ident}</td><td class=num>{nhit}</td><td>{bs}</td></tr>")

n_real = sum(1 for c in cents if c not in ("E14", "E22"))

if mask:
    mask_html = ("<div class=tblwrap><table class=tbl style='width:auto'><tbody>" + "".join(
        f"<tr><td>{html.escape(k)}</td><td class=num>{html.escape(v)}</td></tr>" for k, v in mask.items())
        + "</tbody></table></div>")
    mask_tag = '<span class="tag tag-ok">done</span>'
else:
    mask_html = ('<p class=muted>Running on therioserver (<code>/home/toki/satpipe_eeu/satmask/</code>). '
                 'Masked base pairs and region counts appear here when it finishes.</p>')
    mask_tag = '<span class="tag tag-partial">running</span>'

PAGE = f"""<!doctype html>
<html lang="en"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Erinaceidae SINE &mdash; hedgehogs and gymnures</title>
<style>
:root {{ --fg:#222; --bg:#f5f6f8; --card:#fff; --accent:#4C72B0; --muted:#666; --border:#e2e2e2; }}
* {{ box-sizing: border-box; }}
body {{ font-family: -apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; background:var(--bg); color:var(--fg); margin:0; padding:0; }}
header {{ background: linear-gradient(135deg, #2c3e50, #4C72B0); color:#fff; padding:28px 36px; }}
header h1 {{ margin:0 0 6px 0; font-size:1.7rem; }}
header .sub {{ opacity:.85; font-size:.95rem; max-width:120ch; }}
main {{ margin:0; padding:28px 36px; }}
section.card {{ background:var(--card); border:1px solid var(--border); border-radius:8px; padding:20px 24px; margin:18px 0; box-shadow:0 1px 3px rgba(0,0,0,0.05); }}
section.card h2 {{ margin-top:0; font-size:1.1rem; color:#2c3e50; border-bottom:1px solid var(--border); padding-bottom:8px; }}
section.card h3 {{ font-size:1rem; color:#2c3e50; margin:18px 0 6px; }}
p, li {{ max-width:120ch; }}
.muted {{ color:var(--muted); }}
.tbl {{ border-collapse:collapse; font-size:.86rem; margin:8px 0; }}
.tbl th,.tbl td {{ border:1px solid var(--border); padding:5px 9px; text-align:left; }}
.tbl th {{ background:#f0f3f7; }}
.tbl tbody tr:nth-child(even) {{ background:#fafbfd; }}
.tbl td.num {{ font-variant-numeric:tabular-nums; text-align:right; }}
.tag {{ display:inline-block; border-radius:3px; padding:1px 6px; font-size:.78rem; font-weight:600; }}
.tag-ok {{ background:#d4edda; color:#155724; }}
.tag-partial {{ background:#fff3cd; color:#856404; }}
.tag-no {{ background:#f0f0f0; color:#777; }}
a.btn {{ display:inline-block; background:var(--accent); color:#fff; padding:4px 12px; border-radius:4px; font-size:.84rem; text-decoration:none; margin:2px 2px 2px 0; }}
a.btn:hover {{ background:#2c3e50; }}
a.btn.secondary {{ background:#6c757d; }}
a {{ color:var(--accent); }}
.species-grid {{ display:grid; gap:16px; grid-template-columns: repeat(auto-fit, minmax(320px,1fr)); }}
.sp-card {{ border:1px solid var(--border); border-radius:7px; padding:14px 16px; background:#fff; }}
.sp-card h3 {{ margin:0 0 4px; font-size:1rem; color:#2c3e50; }}
.sp-card .sci {{ font-style:italic; color:var(--muted); font-size:.88rem; }}
.sp-card .actions {{ margin-top:10px; }}
.steps td:first-child {{ white-space:nowrap; }}
code {{ font-size:.85em; overflow-wrap:anywhere; }}
.tblwrap {{ max-width:100%; overflow-x:auto; }}
</style></head><body>
<header>
  <h1>Erinaceidae SINE &mdash; hedgehogs and gymnures</h1>
  <div class="sub">Short interspersed nuclear elements (SINEs) of four Erinaceidae genomes: two hedgehogs
  (<i>Erinaceus europaeus</i>, <i>Atelerix albiventris</i>) and two gymnures (<i>Neohylomys vietnamensis</i>,
  <i>Neotetracus sinensis</i>), and the satellite DNA that has to be masked before the SINE subfamilies are rebuilt.
  <a href="index.html" style="color:#fff;">&larr; Tal SINE main page</a></div>
</header>
<main>

<section class="card">
  <h2>Species</h2>
  <div class="species-grid">
    <div class="sp-card">
      <h3>eri / eeu <span class="tag tag-partial">subfamilies under re-validation</span></h3>
      <div class="sci">Erinaceus europaeus &mdash; European hedgehog (Erinaceinae)</div>
      <div style="font-size:.82rem;color:var(--muted);margin-top:4px;">
        Genome mEriEur2.1 (<a href="https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_950295315.1/" target="_blank">GCF_950295315.1</a>).
        First run on KIT: 8 subfamilies (e1-1..e1-4, e2-1..e2-4), 1,735,888 assigned copies, checked against ERI-1/ERI-2
        (Borodulina 2001). Current run: bank11 (8 consensuses, e1-4 and e2-2 removed) on the satellite-masked genome,
        2026-12-09. Earlier run: bank10 (10 consensuses).
      </div>
      <div class="actions">
        <a class="btn" href="eri/runs/eeu_bank11/report.html"><i>E. europaeus</i> &mdash; bank11 run 2026-12-09, all plates</a>
        <a class="btn secondary" href="eri/runs/eeu_bank10/report.html">bank10 run 2026-11-28</a>
        <a class="btn secondary" href="eri/report.html">First run (KIT) &mdash; full report</a>
        <a class="btn secondary" href="javascript:void(0)" onclick="openMSA('eri/alignments/eri_consensuses.aln.fa','eri all consensi')">All consensuses in alignment viewer</a>
        <a class="btn secondary" href="javascript:void(0)" onclick="openMSA('eri/alignments/eri_candidate_consensuses_vs_sinebase.aln.fa','eri candidate consensi vs SINEbase ERI-1/ERI-2')">Candidate consensuses vs SINEbase ERI-1/ERI-2</a>
        <a class="btn secondary" href="eri/unique_flank_tribes.html">Unique-flank tribes search (0/48 pass)</a>
        <a class="btn secondary" href="eri/LOG.md">Analysis log</a>
      </div>
    </div>
    <div class="sp-card">
      <h3>aal <span class="tag tag-partial">bank10 run done</span></h3>
      <div class="sci">Atelerix albiventris &mdash; four-toed hedgehog (Erinaceinae)</div>
      <div style="font-size:.82rem;color:var(--muted);margin-top:4px;">
        Genome GWHEQWD00000000 (25 sequences). Same 10-consensus bank as <i>E. europaeus</i>; compared with the
        consensuses of the <i>Atelerix</i> SINE paper (Genes 16:397). Satellite step not started.
      </div>
      <div class="actions">
        <a class="btn" href="eri/runs/aal_bank10/report.html"><i>A. albiventris</i> &mdash; bank10 run 2026-11-28, all plates</a>
        <a class="btn secondary" href="eri/LOG.md">Analysis log (shared with eri)</a>
      </div>
    </div>
    <div class="sp-card">
      <h3>ava <span class="tag tag-partial">preliminary &middot; pending manual review</span></h3>
      <div class="sci">Neohylomys vietnamensis &mdash; Vietnam hedgehog / hairy hedgehog (Galericinae)</div>
      <div style="font-size:.82rem;color:var(--muted);margin-top:4px;">
        New hybrid Oxford Nanopore (ONT) + Illumina assembly. Step-1 search complete: 1,800,089 candidate loci,
        no subfamilies assigned yet; 30,000-locus sample ready for manual grouping. De novo arm (AnnoSINE2 +
        fragment scan): 64,355 candidates &rarr; 59,391 after k-mer thinning &rarr; 1,187 chunk consensuses, for
        manual review. Satellite step not started.
      </div>
      <div class="actions">
        <a class="btn secondary" href="javascript:void(0)" onclick="openMSA('ava/alignments/ava_subfam_input_30k.aln.fa','ava 30k-locus sample, 600 chunk consensi')">30k-locus sample (600 chunk consensuses)</a>
        <a class="btn secondary" href="javascript:void(0)" onclick="openMSA('ava/alignments/ava_denovo_candidates_1187chunks.aln.fa','ava de novo candidates, 1187 chunk consensi')">De novo candidates (1,187 chunk consensuses)</a>
        <a class="btn secondary" href="ava/LOG.md">Analysis log</a>
      </div>
    </div>
    <div class="sp-card">
      <h3>svk <span class="tag tag-partial">preliminary &middot; pending manual review</span></h3>
      <div class="sci">Neotetracus sinensis &mdash; shrew gymnure (Galericinae)</div>
      <div style="font-size:.82rem;color:var(--muted);margin-top:4px;">
        New hybrid ONT + Illumina assembly. Step-1 search complete: 1,890,839 candidate loci, no subfamilies
        assigned yet; 30,000-locus sample ready for manual grouping. Satellite step not started.
      </div>
      <div class="actions">
        <a class="btn secondary" href="javascript:void(0)" onclick="openMSA('svk/alignments/svk_subfam_input_30k.aln.fa','svk 30k-locus sample, 600 chunk consensi')">30k-locus sample (600 chunk consensuses)</a>
        <a class="btn secondary" href="svk/LOG.md">Analysis log</a>
      </div>
    </div>
  </div>
</section>

<section class="card">
  <h2>Satellites &mdash; <i>Erinaceus europaeus</i></h2>
  <p>The bank10 subfamilies e1-4 (420 assigned copies) and e2-2 (590) are not valid SINE subfamilies. They are studied
  as satellite DNA, and the genome is satellite-masked before SINEderella is run again with bank11 (bank10 without
  e1-4 and e2-2). Satellites are found with satpipe (tandem repeat discovery; Tandem Repeats Finder, TRF, on the whole
  genome, chromosomes scanned in chunks). Genome: <code>therioserver:/home/toki/tmp/gymnure_keratin/genomes/EEU_pri.fa</code>.</p>
  <div class="tblwrap"><table class="tbl steps"><thead><tr><th>Step</th><th>Status</th><th>Result</th></tr></thead><tbody>
    <tr><td>1. satpipe discovery, whole genome</td><td><span class="tag tag-ok">done</span></td>
      <td>{len(cents)} stage-8 clusters ({n_real} discovered + 2 placeholders for e1-4/e2-2). No discovered monomer matches
      e1-4 or e2-2. Run <code>therioserver:/home/toki/satpipe_eeu/eeu_full2/run</code>.</td></tr>
    <tr><td>2. SINE-derived arrays</td><td><span class="tag tag-ok">done</span></td>
      <td>{len(arrays)} TRF arrays (period 150&ndash;700 bp, &ge; 5 copies) hold e1-4/e2-2 hits: {len(merged)} regions,
      {merged_bp:,} bp. Their units match e2-1, e2-3longA or e2-4(long) best; e1-4/e2-2 only as weaker cross-hits.</td></tr>
    <tr><td>3. Satellite-masked genome</td><td>{mask_tag}</td>
      <td>Mask = every TRF array with period &ge; 80 bp and &ge; 5 copies, plus the satpipe expanded arrays of 47 families and the SINE-derived arrays of step 2.</td></tr>
    <tr><td>4. SINEderella re-run with bank11 on the masked genome</td><td><span class="tag tag-ok">done</span></td>
      <td><a href="eri/runs/eeu_bank11/report.html">Report</a>. Bank <a href="https://github.com/Toki-bio/Tal/blob/main/eri/atelerix/bank11_eeu.fa">eri/atelerix/bank11_eeu.fa</a>
      ({len(bank11)} consensuses). Loci: {tot["SINE"]:,} SINE, {tot["grey"]:,} grey, {tot["not_SINE"]:,} not_SINE.
      Run <code>therioserver:/home/toki/sine_runs/Eeu/bank11c/run_20261209_175858</code>, SINEderella b9228fc.</td></tr>
    <tr><td>5. Satellite screen of the re-run</td><td><span class="tag tag-ok">done</span></td>
      <td>{len(kindA):,} tandem arrays of SINE units (kind A) are still found and removed by SINEderella's own screen.
      <a href="satellites/viewer.html?loci=eri/runs/eeu_bank11/satellites/loci.kindA.bed&amp;ind=eri/runs/eeu_bank11/satellites/indication.tsv">Open in the satellite viewer</a>.</td></tr>
  </tbody></table></div>

  <h3>bank11 subfamilies</h3>
  <div class="tblwrap"><table class="tbl"><thead><tr><th>Subfamily</th><th>Assigned</th><th>SINE</th><th>grey</th><th>not_SINE</th></tr></thead>
  <tbody>{b11_rows}</tbody></table></div>
  <p class="muted" style="font-size:.84rem;">Source: <code>eri/runs/eeu_bank11/assignment_stats.tsv</code> and
  <code>verdict_summary.tsv</code> (from the run's <code>step2/step2_output/loci_verdict.tsv</code>).</p>

  <h3>Mask</h3>
  {mask_html}

  <h3>Viewers</h3>
  <a class="btn" href="javascript:void(0)" onclick="openMSA('eri/alignments_pending/eeu_e14e22_sat_units.aln.fa','E. europaeus: units of the SINE-derived arrays + e1-4, e2-2, e2-1, e2-3longA, e2-4long')">Array units vs SINE consensuses (alignment viewer)</a>
  <a class="btn secondary" href="https://github.com/Toki-bio/Tal/blob/main/eri/satellites/cross_species_centroids.fa">satpipe centroids (FASTA, {len(cents)})</a>
  <a class="btn secondary" href="https://github.com/Toki-bio/Tal/blob/main/eri/satellites/multi5.tsv">Array table (TSV)</a>
  <p class="muted" style="font-size:.84rem;">The unit alignment holds {aln_units} array units (each rotated so that the position matching SINE
  position 1 comes first) and {aln_cons} consensuses; MAFFT <code>--localpair</code>. Script <code>therioserver:/home/toki/tmp/t10_aln.sh</code>.</p>

  <h3>SINE-derived arrays ({len(arrays)} TRF rows, longest first)</h3>
  <div class="tblwrap"><table class="tbl"><thead><tr><th>Location</th><th>Length, bp</th><th>Period</th><th>Copies</th><th>TRF identity, %</th>
    <th>e1-4/e2-2 hits</th><th>Best SINE consensus for the unit</th></tr></thead><tbody>
  {"".join(rows)}
  </tbody></table></div>
  <p class="muted" style="font-size:.84rem;">Source: <code>therioserver:/home/toki/satpipe_eeu/eeu_full/sat300/multi5.tsv</code> and
  <code>best_e2.tsv</code> (copies in <a href="https://github.com/Toki-bio/Tal/tree/main/eri/satellites">eri/satellites/</a>);
  best consensus by ssearch36 on the doubled unit against bank10.</p>

  <h3>Other species</h3>
  <p class="muted"><i>Atelerix albiventris</i>, <i>Neohylomys vietnamensis</i>, <i>Neotetracus sinensis</i>: satellite step not started.</p>
</section>

<section class="card">
  <h2>Re-validation of the other <i>E. europaeus</i> subfamilies</h2>
  <p>The owner reads the subfamily plates of the eight remaining subfamilies in the
  <a href="eri/runs/eeu_bank10/report.html">bank10 report</a>. Observations and the resulting changes to bank11 are
  recorded in the <a href="eri/LOG.md">analysis log</a> and listed here.</p>
  <p class="muted">No observations recorded yet.</p>
</section>

</main>
<script>
const RAW = 'https://raw.githubusercontent.com/Toki-bio/Tal/main/';
const MSA = 'https://toki-bio.github.io/MSA-viewer/';
function openMSA(relPath, title) {{
  window.open(MSA + '?url=' + encodeURIComponent(RAW + relPath) + '&title=' + encodeURIComponent(title), '_blank');
}}
</script>
</body></html>
"""

with open(os.path.join(ROOT, "hedgehogs.html"), "w", encoding="utf-8", newline="\n") as f:
    f.write(PAGE)
print("hedgehogs.html written:", len(arrays), "arrays,", len(merged), "regions,", merged_bp, "bp,", len(cents), "centroids")
