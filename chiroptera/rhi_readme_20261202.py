"""README.md for rhi_final_20261202 / rhi2_final_20261202 (Rhinolophus hipposideros mRhiHip2 hap1 / hap2), same layout as
rfe_final_20261115/README.md. Every number is read from the published files in the run folder:
loci_verdict.tsv.gz (verdicts), families.tsv (subfamily -> family), family_view/family_view.summary.tsv,
family_view/partial_stretches.tsv and partial_copies.tsv, pipeline_stages.txt (code version and times).
Usage: python rhi_readme_20261202.py rhi rhi2   (run from anywhere; ROOT = repository root)."""
import collections, csv, gzip, os, re, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GEN = {"rhi": ("hap1", "GCA_964194185.1", "mRhiHip2.hap1.1", "rhi.fna"),
       "rhi2": ("hap2", "GCA_964194215.2", "mRhiHip2.hap2.2", "rhi2.fna")}


def rows(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


for code in sys.argv[1:]:
    run = f"{code}_final_20261202"
    d = os.path.join(ROOT, run)
    hap, acc, asm, fna = GEN[code]
    fam_of = {}
    for line in open(os.path.join(d, "families.tsv"), encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2:
            fam_of[f[0]] = f[1]
    tot = collections.Counter()
    fam = collections.defaultdict(collections.Counter)
    subs = collections.defaultdict(set)
    for r in csv.DictReader(gzip.open(os.path.join(d, "loci_verdict.tsv.gz"), "rt", encoding="utf-8"), delimiter="\t"):
        tot["list"] += 1
        tot[r["verdict"]] += 1
        if r["assignment_status"] == "assigned":
            tot["assigned"] += 1
            F = fam_of.get(r["subfamily"], "?")
            fam[F]["n"] += 1
            fam[F][r["verdict"]] += 1
            subs[F].add(r["subfamily"])
    stages = open(os.path.join(d, "pipeline_stages.txt"), encoding="utf-8").read().splitlines()
    m = re.search(r"start (\S+ \S+) \S+ code (\w+)", stages[0])
    t0, ver = (m.group(1), m.group(2)) if m else ("?", "?")
    t1 = stages[-1].split("done ")[1][:19] if "done" in stages[-1] else "?"
    other = "rhi2_final_20261202" if code == "rhi" else "rhi_final_20261202"
    L = [f"# {run}", "",
         f"*Rhinolophus hipposideros* (rhi), {hap} of the DToL assembly mRhiHip2 (`{acc}`, {asm}; mitogenome removed),",
         f"run identical to `rfe_final_20261115` and `rsi_final_20261102`: SINEderella main {ver}, bank `bank21_nor1` (the *Rhinolophus",
         "sinicus* bank, 21 consensuses), families as `rsi_families_nor1.tsv` (Rhin, MEG); regular search, composite-piece search, end",
         "extension, unit/composite vote rule, 5' flank mask, border loop with the junction design. therioserver",
         f"`/home/toki/rhin/{run}/` (genome `/home/toki/rhin/genomes/{fna}`, launcher",
         "`/home/toki/rhin/final_bank_20261026/launch_final_20261102.sh`, code `/home/toki/SINEderella_main_20261102`); flank scan stages",
         f"1-7 and the report rebuild as for rfe_final_20261115. The other haplotype is `{other}`.", "",
         f"- Run: start {t0}; done {t1}.",
         "- Reads of 198 individuals of this species (PRJNA1335558; Jenkins et al. 2025 bioRxiv 10.64898/2025.12.28.696742) are the next",
         "  step: SINE insertions absent from this reference.", "",
         "## Verdicts (every copy; `loci_verdict.tsv.gz`, rules SINEderella `docs/VERDICTS.md`)", "",
         "| | copies |", "|---|---|",
         f"| copies in the list | {tot['list']:,} |",
         f"| assigned to a subfamily | {tot['assigned']:,} |",
         f"| SINE loci (all copies) | {tot['SINE']:,} |",
         f"| grey zone (all copies) | {tot['grey']:,} |",
         f"| not SINE (all copies) | {tot['not_SINE']:,} |", "",
         "Copies without a subfamily are listed as not SINE in this table, partial copies included (below).", "",
         "Per family (copies assigned to a subfamily):", "",
         "| family | subfamilies with copies | assigned | SINE | grey | not SINE |", "|---|---|---|---|---|---|"]
    for F in sorted(fam):
        k = fam[F]
        L.append(f"| {F} | {len(subs[F])} | {k['n']:,} | {k['SINE']:,} | {k['grey']:,} | {k['not_SINE']:,} |")
    L += ["", "## Family roll-up and partial copies (`family_view/`)", "",
          "| family | copies | subfamily-firm | near tie | family only | not firm |", "|---|---|---|---|---|---|"]
    for r in rows(os.path.join(d, "family_view", "family_view.summary.tsv")):
        L.append(f"| {r['family']} | {int(r['copies']):,} | {int(r['subfamily_firm']):,} | {int(r['subfamily_near_tie']):,} | "
                 f"{int(r['family_firm_only']):,} | {int(r['not_firm']):,} |")
    pc = os.path.join(d, "family_view", "partial_copies.tsv")
    n_pc = sum(1 for _ in open(pc, encoding="utf-8")) - 1 if os.path.exists(pc) else 0
    st = rows(os.path.join(d, "family_view", "partial_stretches.tsv"))
    L += ["", f"Partial copies: {n_pc:,} rows in `partial_copies.tsv`; {len(st)} stretches (`partial_stretches.tsv`). Largest stretches:", "",
          "| stretch | copies | median length | spans |", "|---|---|---|---|"]
    for r in sorted(st, key=lambda r: -int(r["Copies"]))[:8]:
        L.append(f"| {r['Stretch']} | {int(r['Copies']):,} | {r['Median_length']} | {r['Spans'].replace(',', ', ')} |")
    L += ["", "## Contents", "| Path | What |", "|---|---|",
          "| `report.html` | full report |",
          "| `flank_verdict.tsv` | per-subfamily verdicts (the per-copy `loci_verdict.tsv.gz` is on therioserver; `*.gz` is not committed here) |",
          "| `family_view/` | family roll-up per copy, partial copies, stretches, the composite stretches searched in step 1 |",
          "| `alignments/` | plates (SINE loci, topped up with grey copies marked [grey]) |",
          f"| `alignments/{code}_all_copies_subfam30k.aln.fa` | step 1 SubFam: 600 chunk consensuses of 30,000 random copies of all subfamilies, aligned with the bank consensuses |",
          "| `end_extension/` | step 1 end extension: per group and side (`ends_extension.tsv`), every moved locus (`loci_extended.tsv`) |",
          "| `trna_plates/` | each consensus against its best tRNA gene (SINEderella `tools/trna_plates.py`) |",
          "| `continuation/`, `flankscan/` | continuation check; flank scan stages 1-7 |",
          "| `assignment_stats.tsv`, `summary.by_subfam.tsv` | per-consensus numbers |",
          "| `flank_twins.tsv`, `array_flag.tsv`, `satellites/` | flank twins, tandem-array share, satellite screen |",
          "| `length_variants/`, `consensus_audit/` | length-version test; each consensus rebuilt from its copies |",
          "| `composite_units.tsv`, `consensus_blocks.tsv`, `unit_rule_*.tsv` | composites read as units; the bank as blocks; unit/composite vote rule |",
          "| `manifest.txt`, `pipeline_stages.txt` | tool versions and command; stage times (the bank `consensuses.clean.fa` is on therioserver; `*.fa` is not committed here) |",
          "", f"README made by `chiroptera/rhi_readme_20261202.py` from the files in this folder."]
    open(os.path.join(d, "README.md"), "w", encoding="utf-8", newline="\n").write("\n".join(L) + "\n")
    print(code, tot["list"], tot["assigned"], tot["SINE"], tot["grey"], tot["not_SINE"])
