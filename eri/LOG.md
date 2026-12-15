# eri (Erinaceus europaeus) — analysis log

*Scoped to this species only — see the main [WORKFLOW.md](../WORKFLOW.md) for the
shared Tal SINE pipeline this reuses. Genome: GCF_950295315.1 (mEriEur2.1).*

**Server: KIT** (`toki@85.89.102.78`), **not DRAGEN** — a different server
than every other species page on this site. **Current/live run root**:
`/data/W/toki/Genomes/Mammalia/Eulipotyphla/Erniacidae/run_20260820_221537`
(assignment output at `step2/step2_output/`, alignments/scripts at
`/data/V/toki/tmp/` and `/data/V/toki/bin/`). The earlier `run_20260820_204827`
referenced just below hit a real bug and was abandoned, superseded by this one.

---

## 2026-08-20 — Initial run: hit a real SubFam bug

First `SINEderella` invocation on this genome
(`GCF_950295315.1_mEriEur2.1_genomic.fna`, 2 known consensuses ERI-1/ERI-2 from
Borodulina 2001, run directory `run_20260820_204827` on KIT) completed genome
sanitization, ran Step 1 search & extract successfully (1,548,346 candidate loci
extracted, 251,355 hits for ERI-1 / 1,312,311 hits for ERI-2), then **failed** at
Step 1's SubFam clustering sub-step:

```
/data/V/toki/bin/SINEderella/SubFam: 7: /data/V/toki/bin/SINEderella/SubFam: [[: not found
/data/V/toki/bin/SINEderella/SubFam: 11: /data/V/toki/bin/SINEderella/SubFam: Syntax error: "(" unexpected
```

**Root cause**: `SubFam`'s shebang was `#!/bin/sh`, but the script body used
bash-only syntax (`[[ ]]` test brackets, array assignment). On KIT, `/bin/sh` is
dash, which doesn't support either — 100% reproducible on every invocation.
Confirmed identical bug in the canonical GitHub copy
(`Toki-bio/SINEderella`), not local drift. Also confirmed the same failure had
already silently occurred in an earlier, unrelated run (the dog/*Canis
familiaris* validation run) without being noticed, since that run's Step 2
onward was resumed manually, bypassing the orchestrator's fatal-exit check on
Step 1.

**Fixed**: shebang changed to `#!/bin/bash` (single-line diff). Deployed to the
live shared tool path (`/data/V/toki/bin/SINEderella/SubFam`, PATH-resolved by
every invocation, not a per-run frozen copy) and committed/pushed to
`Toki-bio/SINEderella` (`main`, commit `8feb497`/merge `8c65436`), alongside two
other fixes made the same session (LEAK-detection dead-code fix in
`step2_asSINEment.sh`, python3-version auto-detect fix in `step4_plots.sh`).

A second attempt to restart the full `SINEderella` pipeline was interrupted by
the user mid-genome-sanitization (`run_20260820_210902`) — that run's
`genome.clean.fa` was left at 0 bytes (confirmed directly), so it was abandoned
rather than resumed (SINEderella's `--resume` mode only checks file
existence/non-emptiness, not completeness, so resuming a truncated genome file
would have silently run the full pipeline on corrupt input).

## 2026-08-20 — Reused Step 1's output, ran Step 2 manually

Rather than redo the expensive Step 1 search from scratch, reused the *original*
run's already-complete `genome.clean_step1/extracted.fasta` (1,548,346 sequences,
produced before SubFam killed the run) directly as Step 2's input — same pattern
used for the dog genome validation run. Deployed the fixed (LEAK-tracking)
`step2_asSINEment.sh` into `run_20260820_204827/`, launched:

```bash
bash step2_asSINEment.sh consensuses.clean.fa genome.clean_step1/extracted.fasta 48 step2/step2_output
```

**Result**: 1,548,011/1,548,346 unanimous (10/10 votes), 1,276,402 passing all
criteria (82.4%) — ERI-1: 236,299 sequences, ERI-2: 1,311,712 sequences.

## 2026-08-20 — Ran the now-fixed SubFam directly against the original sample

`genome.clean_step1/subfam_input/input.fasta` (the 30,000-sequence sample SubFam
was originally given before crashing) still existed from the first attempt.
Ran the fixed `SubFam` directly against it (not through the full orchestrator,
since Step 1 as a whole was bypassed):

```bash
export PATH=/data/V/toki/bin/SINEderella:$PATH
cd run_20260820_204827/genome.clean_step1/subfam_input
SubFam input.fasta 50
```

Completed successfully in 4m9s ("Reordering bank and making consensus
sequences" → "Aligning consensus sequences" → "Final alignment" → "Job
completed"), producing `input.clw` — an alignment of ~600 per-chunk consensus
sequences (each chunk MAFFT-aligned independently, then all chunk-consensuses
aligned together in a final cross-chunk step), not a raw alignment of the
original 30,000 sequences and not true CLUSTAL block format despite the `.clw`
extension (plain gapped FASTA). Downloaded locally.

## 2026-08-20/21 — Manual clustering into candidate subfamilies

User manually inspected `input.clw` and clustered the per-chunk consensus
sequences into two candidate subfamily groups:
- **ERI-1-like**: e1-1 (36 seqs, closest match to the literature ERI-1
  consensus), e1-2 (19 seqs), e1-3 (32 seqs), e1-4 (3 seqs)
- **ERI-2-like**: e2-1 (225 seqs), e2-2 (4 seqs), e2-3 (231 seqs), e2-4 (44 seqs)

Result aligned against the original SINEbase/literature ERI-1 and ERI-2
consensus sequences (Borodulina 2001) — see
[`alignments/eri_candidate_consensuses_vs_sinebase.aln.fa`](alignments/eri_candidate_consensuses_vs_sinebase.aln.fa).

**Next step (user, not yet done)**: run `SINEderella` against this new,
expanded candidate consensus set (8 sequences instead of 2) to get a real
subfamily classification, then extract top100/rand100/subfam alignments per
subfamily (see [`scripts/`](scripts/)) and build a full `report.html` matching
the other 6 Tal species.

## 2026-08-21 — Second SINEderella run against the 8-consensus candidate set

Ran the full pipeline (`run_20260820_221537` on KIT) using
`eri_candidates8.fasta` → `consensuses.clean.fa` (8 sequences: e1-1..e1-4,
e2-1..e2-4) as the reference bank. Step 1 (search+extract) and Step 2
(assignment) both completed. All 8 candidates received real genomic hits —
none came back empty:

| Subfamily | Assigned copies |
|---|---|
| e1-1 | 123,749 |
| e1-2 | 146,021 |
| e1-3 *(header has no space: `e1-3consensus_32seqs`, inherited from the source consensus file, not fixed here)* | 83,033 |
| e1-4 | 10,859 |
| e2-1 | 631,692 |
| e2-2 | 11,578 |
| e2-3 | 647,525 |
| e2-4 | 81,431 |

## 2026-08-21 — Extraction script: found and adopted the real Tal precedent

The first version of `scripts/extract_top100_rand100_subfam.sh` (staged
2026-08-20, described above) was written without an exact precedent —
its own header said so explicitly. Two problems surfaced when actually
running it against real data:

1. **Wrong sampling method.** It used a custom seeded Python
   `random.sample()` for `rand100`. The project has its own dedicated tool
   for this, `/data/V/toki/bin/sample N file.fa` (unseeded, `shuf`-based),
   which is the one that should be used for reproducing the same convention
   as the rest of the site.
2. **Missing genomic flanks.** The first version aligned the raw matched
   region only. The real Tal species pages include 50bp-left/70bp-right
   genomic flanks around each copy (for TSD inspection) — confirmed by two
   independent pieces of evidence: the Tal repo's own commit history
   (`"Add flanked alignments (50+70bp)"`, `"...flanked versions (50bp left,
   70bp right)"`) and direct user confirmation.

Searched KIT directly for the actual script that produced the existing
saq/ccr/etc. alignments (git history in the Tal repo itself only ever
contains the *output* `.aln.fa` files, never a generation script — so this
had to be found on the server, not in either git repo). Found
`/data/V/toki/bin/SINEderella/extract_alignments.sh`, confirmed identical
(md5-matched, modulo text encoding) to `/data/W/toki/
extract_alignments_sq.sh` — the actual script invoked for a prior Tal
run (log at `/data/W/toki/extract_alignments_sq.log`). It implements exactly
this: re-extract flanked copies from the genome via `bedtools slop`+
`getfasta` using coordinates parsed from the SINEderella header format
(`>ctg:start-end(strand)|Subfam|Bits`), then a post-alignment cleanup step
that lowercases and re-justifies the flank bases against the consensus body
boundary. Its own header comment says "30bp left", which conflicts with the
50bp confirmed by the commit history/user — used 50, not 30.

`scripts/extract_top100_rand100_subfam.sh` was rewritten to fold in this
exact real logic (functions renamed/kept close to the original for
traceability) instead of the original from-scratch reimplementation. Key
parts, embedded here since they're the actual mechanism behind every
`top100`/`rand100` alignment on this page:

```bash
# Parse FASTA headers to BED. Header format: >ctg:start-end(strand)|Subfam|Bits
fasta_headers_to_bed(){
  local infile="$1" outfile="$2"
  grep "^>" "$infile" | sed 's/^>//' | awk '{
    id = $1
    n = split(id, parts, "|")
    loc = parts[1]
    strand = "+"
    if (sub(/\([+-]\)$/, "", loc)) {
      i = index(parts[1], "(")
      strand = substr(parts[1], i+1, 1)
    }
    last_colon = 0; rest = loc
    while ((p = index(rest, ":")) > 0) { last_colon += p; rest = substr(rest, p+1) }
    if (last_colon == 0) next
    ctg = substr(loc, 1, last_colon-1)
    coords = substr(loc, last_colon+1)
    split(coords, c, "-")
    if (c[1]+0 >= 0 && c[2]+0 > 0) {
      printf "%s\t%s\t%s\t%s\t0\t%s\n", ctg, c[1], c[2], id, strand
    }
  }' > "$outfile"
}

# Re-extract with FLANK_L=50 / FLANK_R=70 flanks from the genome
extract_flanked(){
  local infile="$1" outfile="$2" tmpd="$3"
  fasta_headers_to_bed "$infile" "$tmpd/flank.bed"
  [[ -s "$tmpd/flank.bed" ]] || { cp "$infile" "$outfile"; return; }
  awk -v OFS='\t' '{print $1,$2}' "${GENOME}.fai" > "$tmpd/genome.sizes"
  bedtools slop -s -l "$FLANK_L" -r "$FLANK_R" -g "$tmpd/genome.sizes" \
    -i "$tmpd/flank.bed" > "$tmpd/flanked.bed" 2>/dev/null || true
  [[ -s "$tmpd/flanked.bed" ]] && bedtools getfasta -s -nameOnly -fi "$GENOME" \
    -bed "$tmpd/flanked.bed" > "$outfile" 2>/dev/null || true
  [[ -s "$outfile" ]] || cp "$infile" "$outfile"
}
```

Full script (including the `postprocess_flanks` alignment-cleanup step, also
carried over from the real precedent): [`scripts/extract_top100_rand100_subfam.sh`](scripts/extract_top100_rand100_subfam.sh).

Re-ran against `run_20260820_221537`; all 8 subfamilies completed. Built and
pushed `report.html` (via `step6_report.py --tal-species-code eri
--no-sineplot`, using this run's own `manifest.txt` — all stdlib, no extra
deps needed since SINEplot's own PCA panel is separate from the internal
mutation-landscape PCA `step6_report.py` builds itself, which ran fine) and
updated `index.html`'s eri card to "full report".

## 2026-08-21 — Two real bugs found in the published alignments after the fact

User caught by eye that the MSA-viewer view of `eri_e1-1_rand100.aln.fa`
showed sequences ending right at the SINE body with no visible flank — I
initially answered wrong, claiming the flank data was present but just not
visually distinguished by MSA-viewer's case-insensitive coloring (partially
true as a separate finding, see below, but not the actual explanation here).
Checked properly and found two real bugs:

**Bug 1 — no real flanks were extracted.** Direct measurement (ungapped
sequence length vs. core-region length parsed from the header coordinates)
showed `ungapped_length == core_length` for every sequence checked — zero
flank bases actually added, despite the script's own log printing
`"OK top100 (100 copies, 50L+70R flanked, + consensus)"` for every
subfamily. Root cause of the false confidence: that log line is printed
*unconditionally* after calling `extract_flanked`, regardless of whether its
internal `bedtools`-failure fallback (silently `cp`s the unflanked input)
triggered. `postprocess_flanks` then lowercased ordinary MAFFT-alignment
edge/indel overhang and made it *look* like real flank data (case-wise),
which is what fooled the first check. The `extract_flanked` mechanism itself
tested correct in every isolated and fresh-debug-run reproduction — the
original failure mode was never conclusively root-caused, so the fix was a
clean re-run with real per-record verification (see below) rather than a
trust-the-log check, plus removing reliance on the log message as any kind
of confirmation.

**Bug 2 — contig names leaked `@U@` instead of `_`.** E.g.
`NC@U@080165.1` instead of `NC_080165.1`. Found via
`grep -n '@U@' /data/V/toki/bin/SINEderella/SINEderella` →
`gsub(/_/,"@U@",hdr)` (line 214) — the orchestrator sanitizes underscores in
contig names for its own internal delimiter safety. `sear`/`sear_multi`
already restore `@U@`→`_` on their own outputs (confirmed:
`sear:588-607`, `sear_multi:378-382`), but this project's extraction
scripts never did, so the substitution leaked all the way to the published
alignment headers.

**Fix**: both `scripts/extract_top100_rand100_subfam.sh` and
`scripts/extract_tribes.sh` now (1) restore `_` from `@U@` on every output
file right before writing it, and (2) get their flanking verified with
direct measurement, not log trust — for the corrected re-run, 20 real
records sampled across 4 different output files were checked
programmatically: `ungapped_length == (header_core_length + 120)` for every
one, and a `grep -c '@U@'` sweep across all output files returned zero
matches, before any file was downloaded or committed.

**Separate, real finding**: MSA-viewer itself renders lowercase and
uppercase bases identically (`script.js:6301-6302`,
`getResidueAnnotationClasses()` calls `.toUpperCase()` before deriving any
CSS class) — so even with genuinely correct flank data, there is currently
no visual way to distinguish flank (lowercase) from body (uppercase) bases
in the viewer. Not yet fixed; would need a `flank` CSS class keyed off
original case before the uppercase-normalization step.

## 2026-08-21 — Tandem-repeat contamination: quantified genome-wide, checked per-Tribe

Follow-up on the periodicity finding above. Ran genome-wide Tandem Repeats
Finder (`/data/V/toki/bin/trf`, parallelized 32-way by contig via
[`run_trf_genome.sh`](scripts/run_trf_genome.sh) — not committed to
`scripts/` yet, see below) against `genome.clean.fa`, then intersected the
result against both the full SINE hit set and each Tribe individually.

**Two real bugs hit and fixed along the way** (documented here since they're
easy to repeat):
1. `trf` (the installed v4.09 build) segfaults above `MaxPeriod≈2000` — every
   value tried from 2200 up crashed it consistently. Empirically verified
   2000 is still sufficient: a direct test on tribe10's known periodic
   region found real tandem content at MaxPeriod=2000 (small microsatellite
   periods of 1/3/4/10bp, recurring in an alternating ~1,160bp/~2,260bp
   pattern that sums to the same ~3,425bp macro-period found earlier) — the
   true tandem unit is tiny, the larger inter-hit spacing is just the
   SINE-query-motif's recurrence interval within the array.
2. First full run "completed" in 1 second with 0 results — `$OUTDIR` was
   passed as a relative path, and each parallel job does `cd "$OUTDIR/dat"`
   before referencing a path built from `$OUTDIR`, breaking resolution
   after the cd. Fixed by resolving `$OUTDIR`/`$GENOME` to absolute paths
   upfront. Second bug, same symptom class: `trf2bed` writes its own
   `<input>.bed` file rather than printing to stdout (looks like it should
   from the command name, isn't) — the script was capturing stdout, getting
   nothing, silently succeeding with an empty merged BED. Fixed by `cat`-ing
   the real per-chunk `.bed` files it produces.

**Genome-wide result**: 1,105,283 merged tandem-repeat intervals, ~103.7Mb
total (~4% of the 2.6Gb genome).

**SINE hit exclusion estimate**: intersecting against all 1,735,888 assigned
SINE hits (`step2_output/assigned.fasta`), **207,492 (11.95%) fall inside a
tandem-repeat interval** and should be excluded from the true SINE copy
count. Per subfamily:

| Subfamily | Total | In tandem | % |
|---|---|---|---|
| e1-1 | 123,749 | 13,244 | 10.7% |
| e1-2 | 146,021 | 29,917 | 20.5% |
| e1-3 *(header: e1-3consensus_32seqs)* | 83,033 | 6,521 | 7.9% |
| e1-4 | 10,859 | 85 | 0.8% |
| e2-1 | 631,692 | 74,333 | 11.8% |
| e2-2 | 11,578 | 141 | 1.2% |
| e2-3 | 647,525 | 75,876 | 11.7% |
| e2-4 | 81,431 | 7,375 | 9.1% |

**Per-Tribe check — finding "proper" tribes with unique flanks**: this is
the direct, authoritative check (vs. the periodicity-in-hit-spacing proxy
used in the previous entry, which turned out to be an unreliable predictor —
see below).

| Tribe | Tandem overlap (of 500 sampled members) |
|---|---|
| tribe02 | **89.0%** — contaminated |
| tribe07 | **89.6%** — contaminated |
| tribe09 | **88.6%** — contaminated |
| tribe01 | 0.2% — clean |
| tribe03 | 0.2% — clean |
| tribe04 | 0.0% — clean |
| tribe05 | 0.0% — clean |
| tribe06 | 0.2% — clean |
| tribe08 | 0.0% — clean |
| tribe10 | 0.0% — clean |

**7 of 10 tribes (01, 03, 04, 05, 06, 08, 10) are genuinely clean, dispersed
SINE families** — not tandem-array artifacts.

**The periodicity proxy from the previous entry was a poor predictor**: it
flagged tribe06/08/09/10 as suspicious (strong periodic SINE-hit spacing,
59-94% regularity) and called tribe02 the cleanest (weakest periodicity,
19%). Direct TRF evidence agrees only on tribe09; it's wrong for tribe02
(actually 89% contaminated despite irregular spacing) and wrong for
tribe06/08/10 (actually clean despite regular spacing). Lesson: periodic
hit-*spacing* and actual tandem-repeat *sequence content* overlap are not
the same signal — a tribe can sit mostly inside satellite DNA with
irregular hit spacing, or have regular hit spacing while sitting almost
entirely outside any TRF-detected tandem region. Direct intersection
against real tandem annotation (this entry) is the reliable check; the
spacing heuristic (previous entry) was only useful for raising the
question, not answering it.

Scripts: [`scripts/run_trf_genome.sh`](scripts/run_trf_genome.sh),
[`scripts/per_subfamily_tandem_overlap.sh`](scripts/per_subfamily_tandem_overlap.sh),
[`scripts/per_tribe_tandem_overlap.py`](scripts/per_tribe_tandem_overlap.py).
Data: [`tandem_analysis/summary.tsv`](tandem_analysis/summary.tsv) (the two
tables above). The full interval/hit BED files (`tandem_repeats.merged.bed`,
1.1M intervals; `sine_hits.in_tandem.bed`, the 207,492 excluded hits) are
*not* committed — repo convention excludes all `*.gz`/raw per-hit BED data
(see `.gitignore`, matches how every other species' `assigned.fasta`/
`all_hits.labeled.bed` etc. are handled). They remain on KIT in
`run_20260820_221537/` (`trf_out/tandem_repeats.merged.bed`,
`sine_hits.in_tandem.bed`) for anyone who wants to audit specific loci.

**Not yet done** (at the time of that entry): the 7 clean tribes hadn't been
re-published as a filtered/labeled subset — see next entry, superseded by
checking further down the size ranking instead.

## 2026-08-21 — Went past the top-10 clusters, found 11 genuinely clean ones

Re-ran the vsearch clustering (`--cluster_fast --id 0.99 --strand plus` on
`genome.clean_step1/extracted.fasta`) to regenerate `clusters.uc` (deleted
by the original run's cleanup — see the intermediates-preservation fix,
same commit that removed the auto-`rm -rf $WORK` from both extraction
scripts). Reproduced the original top-10 tribes exactly (same cluster IDs,
same sizes) — confirms the clustering is deterministic, not an artifact of
run-to-run variation.

Checked 50 more clusters, ranks 11&ndash;60 by size (133&ndash;373 members,
below the size range the original 10 "Tribes" were drawn from), for the
same two criteria as the tandem-repeat entry above: genuine per-member
flank uniqueness (singleton left+right flank, not shared with any other
cluster member) and TRF tandem-repeat overlap.

**11 of 50 pass both convincingly**:

| Cluster | Size | Singleton-flank | Tandem overlap |
|---|---|---|---|
| 449354 | 373 | 59.8% | 1.9% |
| 11535 | 229 | 79.0% | 12.7% |
| 159155 | 222 | 81.5% | 26.6% |
| 24069 | 199 | 72.4% | 13.1% |
| 10605 | 146 | 81.5% | 14.4% |
| 19132 | 159 | 74.2% | 1.3% |
| 189222 | 149 | 75.8% | 10.7% |
| 11960 | 149 | 70.5% | 20.1% |
| 447956 | 155 | 63.9% | 20.6% |
| 184652 | 133 | 66.2% | 4.5% |
| 158992 | 133 | 64.7% | 3.8% |

Manually spot-checked the two highest-singleton clusters (`11535`,
`449354`) by eye: left flanks are genuinely distinct strings across
different scaffolds at wildly different coordinates (e.g. `449354`:
`NC_080162.1` at 187M, 190M, 194M, 195M — real dispersed positions, not a
repeated motif). Right flanks in `11535` show a family resemblance
(AT-rich, some shared short substrings) but with real accumulated
divergence between copies, not byte-identical duplication — consistent
with genuine evolutionary drift from a common ancestral insertion, which
is exactly what real dispersed SINE copies are expected to look like.

The other 39/50 checked show the same contamination signature as the
original top-10 (0&ndash;1.8% singleton-flank, mostly exactly 0%) — so this
isn't "everything below the top 10 is clean," specifically these 11 stand
out.

Published as a new page:
[`eri/unique_flank_tribes.html`](unique_flank_tribes.html) (linked from
`index.html` and from `report.html`'s Tribes section) — real MAFFT
alignments (50L+70R flanks, same convention as the rest of the site) built
from each cluster's full membership, plus
[`eri/unique_flank_tribes/summary.tsv`](unique_flank_tribes/summary.tsv)
with the full numbers for all 50 checked (not just the 11 that passed).

**Not yet done** (at the time of that entry): hadn't checked clusters below
rank 60 — see next entry, and the "11 verified" claim below is retracted.

## 2026-08-21 — Correction: the "11 verified" claim doesn't survive a real statistical test

User caught the real problem with the previous entry's methodology: the
"singleton flank" test only checked for **exact-duplicate** flanks. That's
too weak — it doesn't catch flanks that are similar-but-not-identical,
which is exactly the signature ordinary mutation accumulation between
related copies produces. Direct check on `11535` (one of the "best" 11):
mean pairwise difference across its right flanks was only 33.5% (66.5%
identity) with a clearly recognizable shared motif across samples
(`TAACTACAACAATAAA...CAACAAGGGCAACAAAAGGGAATAAATAAAT...`) — obviously
related sequence, not independent DNA, that the exact-match test completely
missed since no two copies were byte-identical.

**Established the real background first**: sampled 2,000 pairs from 300
random unrelated 70bp genomic windows (all contigs) → **25.0% mean pairwise
identity** — matches the theoretical value for independent 4-letter DNA
exactly, confirming no meaningful compositional bias needs correcting for
in this genome.

**Re-scanned properly**: required both left AND right flank mean pairwise
identity (150 sampled member pairs each) to be ≤35% (background + margin)
to count as genuinely unique — not "no exact duplicate," but "statistically
indistinguishable from unrelated DNA." Scanned 48 clusters, ranks 11–500 by
size (all 11 originally-flagged clusters included).

**Result: 0 of 48 pass on both sides.** But a real, informative pattern in
the failures: left (upstream) flanks are often close to background (31–33%
in the previously-published 11) while right (downstream) flanks are
consistently far above it (58–100%, no exception, even in the "best"
clusters). Leading hypothesis, not yet confirmed: SINE 3' ends are
notoriously fuzzy (poly-A tails, AT-rich trailing sequence), so the
original de novo hit-boundary calling likely under-calls the true 3' end —
meaning the "downstream flank" window is still real SINE-tail sequence for
many copies, not independent genomic context. Not tested: whether shifting
the right-flank window further downstream (past the likely fuzzy boundary
zone) recovers background-level identity.

**Standing conclusion, corrected**: no cluster checked so far — the
original top-10 Tribes, nor these 48 further down the ranking — has been
shown to have genuinely independent flanking DNA on both sides. The "11
verified unique-flank clusters" claim from the previous entry is retracted.
[`eri/unique_flank_tribes.html`](unique_flank_tribes.html) updated in place
with a correction notice at the top, the original (now-labeled-retracted)
writeup below it, and the full 48-cluster strict-scan table with real
numbers
([`unique_flank_tribes/strict_scan_summary.tsv`](unique_flank_tribes/strict_scan_summary.tsv)).
The 11 alignment files are kept for reference/audit, not deleted, but
should not be read as verified real dispersed SINE families.

**Not yet done**: the fuzzy-3'-boundary hypothesis is untested. Also
haven't checked clusters below rank 500 (3,484 total clusters with ≥5
members exist) under the corrected criterion.

## 2026-08-21 — e2-3 boundary extension: the fuzzy-3'-boundary hypothesis, tested

User noticed e2-3 copies sometimes appear to continue past the called
consensus border (right side, occasionally left), and asked for a direct
test on e2-3's top100/rand100 sets rather than the Tribes clusters:
stepwise `bedtools slop` extension (50bp increments, cap 1000bp) on each
side, checking at each step whether the newly-added window's pairwise
identity across the 100-member sample has dropped to this genome's
established background (25.0%, +10 margin = 35% threshold — same numbers as
the Unique-Flank Tribes work above).

**Real bug hit and fixed while building this** (worth recording — same bug
class flagged repeatedly in other scripts this project): the script
restored `@U@` → `_` in contig names immediately after parsing
`assigned.fasta`, before using those names to query the genome via
`samtools faidx`. But `genome.clean.fa` itself keeps `@U@`-sanitized contig
names (confirmed directly: `genome.clean.fa.fai` lists `NC@U@080162.1`, not
`NC_080162.1`) — restoring underscores that early broke every coordinate
lookup, and the script silently produced empty/truncated output with no
error under `set -euo pipefail`, plus separately looked like a hang because
the SSH tunnel to KIT was dropping around the same time (both problems were
real, independently, and had to be untangled one at a time). Fixed by
deferring `@U@` restoration to only the final alignment output files.

**Result**:

| Set | Side | Extension needed | Identity at that point |
|---|---|---|---|
| top100 | upstream (5') | 0bp | 17.1% |
| top100 | downstream (3') | 50bp | 33.1% |
| rand100 | upstream (5') | 0bp | 14.8% |
| rand100 | downstream (3') | 50bp | 28.2% |

The upstream (left) side is already at background identity at the
originally-called boundary — no extension needed, the left boundary call
looks correct. The downstream (right) side needed a 50bp extension before
identity dropped to background in both independent samples (top100 and
rand100 agree) — **this confirms the fuzzy-3'-boundary hypothesis** raised
in the previous entry: the original de novo 3' boundary call under-calls
the true SINE end by roughly 50bp for e2-3.

Published as a new section on
[`report.html`](report.html#e2-3-extended) right after the main alignments
table:
[`alignments/eri_e2-3_top100_extended.aln.fa`](alignments/eri_e2-3_top100_extended.aln.fa)
and
[`alignments/eri_e2-3_rand100_extended.aln.fa`](alignments/eri_e2-3_rand100_extended.aln.fa)
(50bp upstream + 120bp downstream flanks — base 50/70 convention plus the
confirmed 50bp extension on the downstream side), raw boundary-scan numbers
in [`e2-3_extend/boundary_results.tsv`](e2-3_extend/boundary_results.tsv).

**Not yet done**: only e2-3 has been tested this way; e1-1..e1-4, e2-1,
e2-2, e2-4 have not been checked for the same fuzzy-boundary effect. This
same stepwise-extension method is also being generalized into a proper
SINEderella pipeline step (`step7_boundary_refine.sh`, applied per-locus
rather than per-sample-set) — not yet run against real eri/scorpion data as
of this entry.

## 2026-08-21 — Correction: the "confirmed" downstream boundary claim is retracted

User caught the real problem by eye, looking at the published alignment
directly: most sequences' downstream ends still visibly share a conserved
motif, contradicting the "confirmed" verdict above. Checked the raw
(unaligned) genomic sequences directly at three offset zones past the hit
end (0–50bp, 50–100bp, 100–120bp) rather than trusting the mean-identity
summary statistic — found the population is **bimodal**: at the
100–120bp zone (the part of the 120bp downstream flank furthest from the
core, well past the "confirmed" ext=50 boundary), roughly half the sampled
sequences still clearly carry the `gcaggcaccgag...cccagcaataa` motif
(`gcaggcaccgagcccagcaataa`, `gcccagcaataaccctggag`, ...) while the other
half look like genuine independent background (`gtcctcctccgccgtcatgc`,
`aaaaaaaaaaagctggagga`, ...).

**Root cause of the false "confirmed" result**: the boundary-scan script
used mean pairwise identity across all 100 sampled members as its single
summary statistic. A population that is half highly-conserved and half
independent random DNA averages to a mean below the 35% threshold even
though a real subset of copies has not reached background at all — mean
identity cannot distinguish "uniformly weakly related" (genuinely
approaching background) from "a persistent conserved subgroup diluted by
an unrelated majority" (not background, just outvoted in the average).
Likely connected to the tandem-repeat contamination already measured for
e2-3 earlier in this file (11.7% of e2-3 hits fall inside a tandem-repeat
interval) — plausible that flanking regions near SINE insertions are
enriched for the same repetitive content, though this hasn't been checked
directly yet.

**The "confirmed" downstream-boundary claim, and the "hypothesis
confirmed" framing, from the previous entry are retracted.**
[`report.html`](report.html#e2-3-extended) updated in place with a
correction notice above the original writeup (kept, not deleted, per the
same pattern as the Unique-Flank Tribes retraction above). The two
extended alignment files are kept for reference/audit, not deleted, but
should not be read as demonstrating a confirmed uniform 3' boundary shift.

**Not yet done**: a proper re-test (fraction of pairs above/below
threshold rather than a mean, and/or directly correlating the
still-conserved subset against tandem-repeat interval overlap) has not
been run. `step7_boundary_refine.sh` (the generalized per-locus version of
this same method, not yet run against real data) uses the identical
mean-identity approach and likely has the same blind spot — worth fixing
there too before it's ever run for real, not just here.

## 2026-08-21 — Proper re-test: fraction-of-pairs, not mean

Rebuilt the test to fix the exact blind spot above: instead of a single
mean pairwise identity, sample up to 1000 pairs per window and compute the
**fraction** of those pairs exceeding a 45% identity cutoff
(`elevated_frac`). A window only counts as background once `elevated_frac`
is within 5 points of this genome's own background `elevated_frac` — which
was measured directly and freshly for this test (500 random unrelated
70bp genomic windows, 3000 sampled pairs): mean identity 13.0%, only
**0.1%** of background pairs exceed 45% identity by chance, so the pass
threshold is 5.1%.

**Result**:

| Set | Side | Extension needed | Elevated fraction at that point |
|---|---|---|---|
| top100 | upstream (5') | 0bp | 2.9% (bg 0.1%, threshold 5.1%) |
| top100 | downstream (3') | 150bp | 1.3% (bg 0.1%, threshold 5.1%) |
| rand100 | upstream (5') | 0bp | 0.4% (bg 0.1%, threshold 5.1%) |
| rand100 | downstream (3') | 100bp | 0.9% (bg 0.1%, threshold 5.1%) |

Re-verified by eye at both the newly-confirmed boundary (raw sequences
genuinely heterogeneous, no shared motif visible in 12 sampled records at
each) and the zone just before it (raw sequences still show the
`gcaggcaccgag...cccagcaataa` motif in ~10-11% of sampled pairs — correctly
rejected by the fraction test). This is a real, not statistically-averaged-
away, confirmation of the fuzzy-3'-boundary hypothesis: the downstream
boundary needed 100-150bp of extension (2-3x more than the retracted first
attempt's 50bp) before the shared motif genuinely disappears. top100 and
rand100 land at slightly different values (150bp vs 100bp) — plausibly
because top100 (bitscore-ranked) systematically selects longer/more-intact
copies whose real 3' extent runs further.

Published as the corrected version of the `report.html#e2-3-extended`
section (the mean-based retraction notice replaced with this method and
result; the wrong-but-retracted `eri_e2-3_{top100,rand100}_extended.aln.fa`
files are kept for audit, the new
[`eri_e2-3_top100_extended_v2.aln.fa`](alignments/eri_e2-3_top100_extended_v2.aln.fa)
/
[`eri_e2-3_rand100_extended_v2.aln.fa`](alignments/eri_e2-3_rand100_extended_v2.aln.fa)
(50L+220R / 50L+170R flanks) are the ones actually linked from the page
now), raw numbers in
[`e2-3_extend/boundary_results_v2.tsv`](e2-3_extend/boundary_results_v2.tsv).

**Still not yet done**: `step7_boundary_refine.sh` (the general pipeline
version) still needs the same fraction-based fix applied before it is ever
run for real — not done as part of this entry, tracked separately. The
tandem-repeat-overlap correlation hypothesis for the still-conserved
subgroup also remains unchecked.

## 2026-08-27 — Re-extraction with the `(+,-)` strand-header fix (flagged in `sco/LOG.md`, done here)

The `(+,-)` malformed-strand-header bug found and fixed while re-extracting
`sco`'s alignments (single-character strand regex `\([+-]\)$` failed to
match a merged/overlapping-hit header like `(+,-)`, silently dropping that
locus's flank and falling back to unflanked raw sequence with no visible
error) was flagged there as also affecting `eri` — ~15,390 of 1.76M
`assigned.fasta` headers here have this pattern (~0.9%), and the fix had
never actually been re-run against this species' published alignments.

Done now: re-ran `extract_top100_rand100_subfam.sh` (already carrying the
fix — "strip ANY trailing parenthetical" — from when it was written, just
never re-executed) against `run_20260820_221537`. All 8 subfamilies
completed cleanly, all three variants each. 22 of 24 files came back with
real content differences from the previously-published versions (the other
2, `e1-4_top100` and `e2-2_top100`, happened to sample zero `(+,-)`-header
loci by chance — expected at ~0.9% affected rate over a 100-sequence
sample). Republished, replacing the old files in place.

## 2026-11-26 — Comparison with the Atelerix albiventris SINE consensuses (Genes 16:397)

Source: PMC12026660, github.com/SystemBio-Sdut/Ata_TEs `data/family_sine.fasta`
(219 consensuses, 144 of them <= 600 bp) and `family_sine_info1.txt` (copy
numbers). Their species is the African hedgehog, ours the European one.
Script: `scripts/atelerix_compare.sh`, run on KIT
`/data/V/toki/tal_eri_atelerix/`; results in `atelerix/`.

- Search: ssearch36, both strands, their 144 against our ten (ERI-1, ERI-2,
  e1-1..e2-4). Match = at least 80 bp aligned and bit score above the best of the
  same sequences shuffled (one shuffle, seed 1: 22.3 bits).
- 87 of 144 match: 43 at >= 85 % identity, 21 at 70-85 %, 23 below 70 %. The
  weak ones are near the null and are not settled matches.
- Control: e1-1 / ERI-1 96.8 % (158 bp), e2-1 / ERI-2 93.8 % (194 bp).
- UnS-1 and UnS-2 pass only weakly (64.9 %, 60.9 %); UnS-3 and UnS-4 do not.
- Plates: `alignments/eri_atelerix_matched.aln.fa` (our ten + 87 + UnS-3, UnS-4
  = 99) and `alignments/eri_atelerix_all_short.aln.fa` (our ten + 144 = 154).
  mafft L-INS-i, `--adjustdirection` (`_R_` = reverse complemented); sequences
  checked identical to the input.
- Not done: SINEderella on an A. albiventris genome.

## 2026-11-26 — SINEderella on Atelerix albiventris, ten-consensus bank (started)

Server therioserver, `/home/toki/sine_runs/Ata/ten10/run_20261126_160931`
(PID 1182286, THREADS 64, SPECIES_CODE aal, no PUBLISH). Code
`/home/toki/SINEderella_main_20261126` at bd2a54e (toy test: 19 PASS, 0 FAIL).
Genome `/home/toki/tmp/atelerix/GWHEQWD00000000.genome.fasta` (25 sequences,
2,789,306,589 bp, total and longest chromosome equal the paper's
`data/genome.length`; assembly QC SOLID). Bank: ERI-1, ERI-2, e1-1 to e2-4.
Owner: subfamilies to be decided from the general SubFam alignment.
Launcher: `scripts/atelerix_sinederella_launch.sh`.
- 18:56 server time: step 3 was in an insertion-sort median (quadratic, hours).
  Fixed in SINEderella e37ee95 (heapsort; medians checked equal on all 10
  subfamilies). Run stopped by its PID tree and resumed from step 3
  (`ten10/resume.sh`): steps 1-2 are by bd2a54e, step 3 onward by e37ee95.
  Summary table written 18:58.
- Speed-ups pushed to SINEderella main: heapsort median (e37ee95) and the end
  extension in bash/awk (`tools/extend_ends.sh`; full Atelerix data identical to
  this run's output, 41 s instead of 23 min). This run does not use the second.

## 2026-11-26 — Atelerix ten10 run finished (19:41 server time, DONE)

1,895,638 loci; 1,668,079 assigned. Verdicts (`step2_output/loci_verdict.tsv`):
SINE 698,805, grey 948,284, not_SINE 248,549 (227,559 unassigned + 20,990
assigned). All 10 subfamilies pass the flank test as interspersed.

| subfamily | assigned | SINE | grey | not_SINE of assigned |
|---|---|---|---|---|
| e2-3 | 874097 | 306955 | 559330 | 7812 |
| e2-1 | 472311 | 243577 | 220980 | 7754 |
| e1-2 | 96299 | 48913 | 45536 | 1850 |
| e1-1 | 92921 | 38815 | 52524 | 1582 |
| e2-4 | 61831 | 25647 | 35605 | 579 |
| e1-3 | 52034 | 26643 | 24356 | 1035 |
| ERI-1 | 13563 | 5859 | 7412 | 292 |
| ERI-2 | 4887 | 2370 | 2440 | 77 |
| e2-2 | 72 | 19 | 44 | 9 |
| e1-4 | 64 | 7 | 57 | 0 |

Local copies (not committed): `atelerix/ten10/aal_subfam_general.aln.fa` (step 1
SubFam alignment, md5 4b09c571...), `atelerix/ten10/report.html` (md5
338abf9d...). The report was built with e37ee95 code, before fee9d5e (soft-
assigned wording). Known log bug: `tools/array_flag.py` prints "0 flagged ARRAY"
although its table flags e1-4 and e2-2. SINEderella main now 3c799fb (step 2
subfamily split in one pass; checked identical on this run's files).
- Published: `alignments/aal_ten10_subfam_general.aln.fa` (general SubFam alignment of the run, owner approved).

## 2026-11-26 — Why half of the loci are grey (flanks masked)

Checked on a sample: a random genome position fails the same flank test in 58.9 % of cases (run: 56.8 % of assigned
copies grey); short-period tandem repeats are under 10 % of the masked bases; the 3 prime flank is masked more than
random, with low-complexity sequence (likely element tails, not tested). Long-unit satellites not excluded. Full table
and script: local C:/work/Raks_COI/results/sinederella_20261126/MASKED_FLANKS.md.
- Long-unit satellites do not explain grey (1.3 % of grey copies have both flanks repeated within 30 kb; random
  8.6 %). Starting the 3 prime flank 100 bp further makes 17.7 % of grey copies testable (5 prime: 5.2 %). Some e2-3
  copies continue past the consensus end (seen in raw sequence, not counted).
- e2-3 is longer than its consensus: 82.6 % of unique copies are 41-100 bp longer after end extension; grey copies
  not extended (length <= 213 bp) continue in 81.6 % of cases, mostly 121-200 bp, past the 100 bp extension cap.

## 2026-11-26 — Longer e2-3 consensus (Atelerix)

`scripts/atelerix_e23_long_consensus.sh`, therioserver
`/home/toki/sine_runs/Ata/ten10/e23_long/` (first it needs short.bed from the
selection step of the same folder). 100 best bit scores per set; copies with a
shared distant flank (160-300 bp after the end) removed: A (unique-flank copies)
86 kept, B (grey, ends not extended, with continuation words) 67 kept. EMBOSS
cons at 35 / 50 / 60 % (35 % calls noise in the flanks). Consensus span at 60 %:
A 282, B 359 positions as called, including a few A-rich bases before the start.
B = e2-3 plus about 150 bp, ending in ...GCAGGCACCGAGCCCAGCAATAACCCTGGAGG(A)n.
Boundaries and subfamily decisions: owner, from the plates (local
`atelerix/ten10/aal_e2-3_long{A,B}.aln.fa`, `aal_e2-3_versions.aln.fa`).
Selection of the sets (writes short.bed, SINE.bed; run first): `scripts/atelerix_e23_long_select.sh`.
- Published (owner approved): `alignments/aal_ten10_e2-3_{versions,longA,longB}.aln.fa`.
- Owner boundary call 2026-11-26: both long forms end at the poly-A near column 430 of the plates. Cut with
  `scripts/atelerix_e23_cut_at_polya.awk` (start = e2-3 start, 50 % bases, 10 A kept): long A 276 bp, long B 349 bp
  (local `atelerix/ten10/e23_long_consensus.fa`).

## 2026-11-26 — Second Atelerix run, 11 consensuses (started 21:43 server time)

therioserver `/home/toki/sine_runs/Ata/ten11/run_20261126_214359` (PID 3515376, THREADS 64, no PUBLISH), code
`SINEderella_main_20261127` at 250cc8a (toy 19 PASS / 0 FAIL; pytest 192 passed). Bank `atelerix/bank11.fa`: the ten
of ten10 with e2-3 replaced by e2-3longA (276 bp) and e2-3longB (349 bp).
- Owner 2026-11-27: yes to an E. europaeus re-run with long A and long B after the Atelerix run 2 finishes. Genome
  therioserver `/home/toki/tmp/gymnure_keratin/genomes/EEU_pri.fa` (1,174 sequences, 2,720,683,831 bp, mEriEur2.1
  names). First: check that the long A / long B boundaries (called on Atelerix copies) hold on European copies.

## 2026-11-27 — Long A / long B in E. europaeus (`scripts/eeu_e23_long_check.sh`)

therioserver `/home/toki/sine_runs/Eeu/e23_check/`, genome EEU_pri.fa. 969,848 hits of the old 203 bp e2-3 (sear
0.8 / 65). By exact words in the next 300 bp: A-like 307,034 (31.7 %), B 38,750 (4.0 %), one B word 66,964 (6.9 %),
neither 557,085 (57.4 %; includes diverged copies). Per type: 100 best bit scores without a shared distant flank,
mafft, cons 35/50/60 %. At 60 %: long A 281 positions, 257 of 258 aligned positions identical to the Atelerix long A;
long B 349, 333 of 333 identical to the Atelerix long B. Both end in the same poly-A. Local plates
`atelerix/eeu_check/eeu_e2-3_long{A,B}.aln.fa` (not published).
- Published (owner approved): `alignments/eeu_ten11_e2-3_long{A,B}.aln.fa`.
- 2026-11-27: satellite and flank-twin speed-ups pushed (SINEderella main 042416f), checked identical on ten10
  (flank twins all 121 files; satellite screen ERI-1 and e2-4 by me, all ten by the agent). ten11 does not use them.
  Queued: `--add` of the paper UnS-1..4 to ten11 (`/home/toki/sine_runs/Ata/uns4/`).

## 2026-11-27 — Atelerix run 2 (ten11) finished 00:54 server time

2,094,319 loci; 1,621,678 assigned; SINE 787,094, grey 813,653, not_SINE 493,572 (472,641 unassigned).
Run 1: 1,895,638 / 1,668,079; 698,805 / 948,284 / 248,549.

| subfamily | run 1 assigned / SINE / grey | run 2 assigned / SINE / grey |
|---|---|---|
| e2-3 | 874097 / 306955 / 559330 | replaced |
| e2-3longA | - | 658710 / 312482 / 340023 |
| e2-3longB | - | 192983 / 95105 / 95784 |
| e2-1 | 472311 / 243577 / 220980 | 463028 / 242733 / 212948 |
| e1-2 | 96299 / 48913 / 45536 | 95048 / 48874 / 44324 |
| e1-1 | 92921 / 38815 / 52524 | 91585 / 38818 / 51198 |
| e2-4 | 61831 / 25647 / 35605 | 50477 / 14297 / 35713 |
| e1-3 | 52034 / 26643 / 24356 | 51604 / 26605 / 23974 |
| ERI-1 | 13563 / 5859 / 7412 | 13399 / 5853 / 7257 |
| ERI-2 | 4887 / 2370 / 2440 | 4749 / 2304 / 2369 |
| e2-2 | 72 / 19 / 44 | 72 / 20 / 43 |
| e1-4 | 64 / 7 / 57 | 23 / 3 / 20 |

End extension moved the 3' end of 2,724 loci (run 1: 785,010). The continuation check flagged 4 groups, all
continuing into e2-3longB (e2-4 assigned: 68 % of 400 sampled, into positions 272-349). Unassigned rose by 245,082;
cause not checked (the 69 bp long-B piece searched separately had 432,862 hits).
Local: `atelerix/ten11/report.html`, `atelerix/ten11/aal_ten11_subfam_general.aln.fa` (not published).
Running next: UnS-1..4 `--add` (`/home/toki/sine_runs/Ata/uns4/`), then E. europaeus with the same bank
(`/home/toki/sine_runs/Eeu/eleven/`, newest code, tests first).

## 2026-11-27 — UnS-1..4 of the Atelerix paper added to run 2 (finished 02:16 server time)

`/home/toki/sine_runs/Ata/uns4/run_add_20261127_005624` (`--add`, code 250cc8a). Non-ACGT letters dropped
(279->276, 196->195, 208->203, 123->121 bp). 2,101,411 loci; the other 11 subfamilies changed by small numbers.

| family | hits >= 80 % length | assigned | SINE | grey | median similarity | flank test | consensus rebuild |
|---|---|---|---|---|---|---|---|
| UnS1 | 13509 | 27 | 2 | 25 | 0.17 | interspersed | UNSTABLE |
| UnS2 | 8229 | 67 | 16 | 51 | 0.24 | interspersed | SHORTER (78-79 of 195 bp) |
| UnS3 | 2577 | 2299 | 9 | 2266 | 0.71 | interspersed | DIVERGED (4-6 mismatches, same length) |
| UnS4 | 4498 | 2908 | 0 | 0 | 0.53 | NOT interspersed: 5' flank still shared at 1000 bp | DIVERGED |

Why the other UnS1 / UnS2 hits were not assigned to them was not checked.
E. europaeus run started 02:22 with a0d3aad (toy and 200 tests passed):
`/home/toki/sine_runs/Eeu/eleven/run_20261127_022251`.

## 2026-11-27 — E. europaeus run, 11 consensuses (finished 04:45 server time, 2 h 23 min)

`therioserver:/home/toki/sine_runs/Eeu/eleven/run_20261127_022251` (a0d3aad). 1,929,872 loci; 1,448,918 assigned;
SINE 736,369, grey 688,479, not_SINE 505,024 (all 11 subfamilies interspersed).

| subfamily | assigned | SINE | grey | median similarity |
|---|---|---|---|---|
| e2-1 | 502191 | 272541 | 220375 | 0.57 |
| e2-3longA | 448748 | 225832 | 216779 | 0.72 |
| e2-3longB | 175472 | 89253 | 83929 | 0.59 |
| e1-2 | 103007 | 51854 | 49025 | 0.48 |
| e1-1 | 92359 | 40687 | 49715 | 0.71 |
| e2-4 | 54457 | 20087 | 33650 | 0.50 |
| e1-3 | 53517 | 27822 | 24469 | 0.43 |
| ERI-1 | 12988 | 5904 | 6823 | 0.63 |
| ERI-2 | 5166 | 2387 | 2723 | 0.41 |
| e2-2 | 591 | 2 | 575 | 0.87 |
| e1-4 | 422 | 0 | 416 | 0.85 |

Continuation check flagged 5 groups, all into the long forms; e2-4 copies continue into the end of e2-3longB in
this species (67 % of 400) as in Atelerix (68 %); e1-4 copies also continue (57 % into longB 206-346).
Local: `eleven/report.html`, `eleven/eri_eleven_subfam_general.aln.fa` (not published).
- 2026-11-27 published (owner approved): `alignments/aal_ten11_subfam_general.aln.fa`, `alignments/eri_eleven_subfam_general.aln.fa`.

## 2026-11-27 — Why unassigned doubled in run 2, and where the UnS hits went

Scripts `scripts/atelerix_why_unassigned_uns.sh`, `scripts/atelerix_why_piece_search.sh`.
- ten11 unassigned 472,641 (ten10 227,559). By half-overlap with ten10 loci: 222,422 unassigned there too, 63,293
  assigned there, 186,926 at places without a ten10 locus. Of the 173,770 new unassigned places with no overlap at
  all, 169,241 (97.4 %) were found only by the separate search with positions 281-349 of e2-3longB (step 1 treats
  longB as a composite and searches the 69 bp piece alone; mean length of these places 78 bp, all places). The 63,293
  loci assigned in ten10 and unassigned now are not explained.
- UnS hit places in the --add run (locus covering >= half of the hit): UnS1 13,509: 63.3 % assigned to e2-3longA,
  15.9 % longB, 15.8 % e2-1, 27 to UnS1. UnS2 8,229: 39.2 % longA, 38.3 % e2-1, 9.2 % longB, 0.5 % UnS2. UnS3 2,577:
  89.2 % UnS3, rest unassigned or none. UnS4 4,498: 64.7 % UnS4, 35.0 % unassigned.

## 2026-11-27 — Rule 1 test (owner yes): "-" stretches not searched as pieces
SINEderella branch commit 1a31f4c (local, not pushed; test fails on old code). Toy 0 FAIL, pytest 200 passed.
Full Atelerix run started 09:39 server time: therioserver `/home/toki/sine_runs/Ata/ten11_nodash/` (bank11), to compare
with ten11. rsi r1 check still to do.
- composite_pieces rewritten in awk (branch commit 2c7d786, on 1a31f4c): identical files to the Python version on 15 real
  unit tables (rsi, rfe, hla, Atelerix, Eeu; MIN_LEN 50 and 30; mawk and gawk). Toy 0 FAIL, pytest 200 passed (server).
  Bat check: rule 1 drops only r10_r8_P18 152-289 (rsi-type banks) and r1_r3_P1_hla020 455-512 (hla bank); r1 head
  pieces are unit-labelled and kept. Not pushed: waiting for the ten11_nodash comparison.

## 2026-11-27 — Rule 1 run (ten11_nodash, finished 11:58, 2 h 19 min) and push

| | run 2 (ten11) | rule 1 (ten11_nodash) |
|---|---|---|
| loci | 2,094,319 | 1,896,745 |
| assigned | 1,621,678 | 1,618,697 |
| SINE | 787,094 | 793,779 |
| grey | 813,653 | 803,967 |
| unassigned | 472,641 | 278,048 |

e2-4: assigned 50,477 -> 47,019, SINE 14,297 -> 20,006. Other subfamilies within a few hundred.
Run time includes the satellite and flank-twin speed-ups (main contained them). Rule 1 + awk composite_pieces pushed to
SINEderella main. Eeu and the UnS addition were made with the old rule (tail piece searched).
- E. europaeus rerun with rule 1 (owner yes), code 2c7d786 (toy 0 FAIL, pytest 200 passed), started 12:46 server time:
  therioserver `/home/toki/sine_runs/Eeu/eleven_v2/run_20261127_124612`.
- 2026-11-27 owner: yes, fix after the awk rewrite, each with a test: (1) needs_border_loop looks for "insufficient", step7 writes
  "insufficient_data"; (2) array_flag log count. Open: deleted non-ACGT letters in consensuses - warn or stop (not answered).
  Session restarted; both rewrite agents (awk verdict scripts, step4 parallel) resumed from scratch (no commits had landed).
- Owner 2026-11-27: warn on removed non-ACGT letters. SINEderella 0971e4f: one WARNING line per consensus in the run
  log (e.g. "ERI-2: 8 letters other than A/C/G/T removed (N:2,R:2,W:1,Y:3); searched as 188 bp"); run goes on.
- Step 4 in parallel pushed (SINEderella f1da547 line, on main): subfamilies THREADS/4 at a time, 4 threads each; Ata 10:45 ->
  3:52, rsi 11:15 -> 4:09 at 24 cores; tables and PNGs byte-identical, PDFs except creation date (agent's comparison; diff read
  by me, not rerun).
- Owner 2026-11-27, option B: array_flag to awk with its own seeded generator (null values will differ slightly from
  Python, identical on every machine); dedicated agent, tests on therioserver and KIT. satellite screen unchanged.
- Step 4 independent check (my script, therioserver /home/toki/tmp/atelerix_s4mine.sh): old 0971e4f vs new f1da547 on Ata
  ten11_nodash inputs, 24 cores: 494 s -> 190 s; 33 of 33 tables/PNGs identical by md5, 22 PDFs identical without dates.

## 2026-11-27 — E. europaeus rerun with rule 1 (eleven_v2, finished 15:20, 2 h 34 min)
`therioserver:/home/toki/sine_runs/Eeu/eleven_v2/run_20261127_124612` (2c7d786).

| | eleven (old rule) | eleven_v2 (rule 1) |
|---|---|---|
| loci | 1,929,872 | 1,767,595 |
| assigned | 1,448,918 | 1,448,691 |
| SINE | 736,369 | 742,241 |
| grey | 688,479 | 682,309 |
| unassigned | 480,954 | 318,904 |

e2-4 SINE 20,087 -> 25,120; other subfamilies within a few hundred. e1-4 and e2-2 still have 0 and 2 SINE loci.
- Owner 2026-11-27: published both rule-1 run reports (results/report.html, unchanged) on the Tal page, eri card:
  `eri/runs/aal_ten11_nodash_run_20261127_093910.html` (from therioserver
  `/home/toki/sine_runs/Ata/ten11_nodash/run_20261127_093910`) and `eri/runs/eeu_eleven_v2_run_20261127_124612.html`
  (from `/home/toki/sine_runs/Eeu/eleven_v2/run_20261127_124612`). Basic reports: no alignment links. Known layout issue
  (pipeline report, not edited): the nucleotide-frequency panels scroll sideways at 1920 px.
- Owner 2026-11-27 "standard view with all plates": E. europaeus run published with publish_run.sh (SINEderella 1ed8961,
  species code eri, log therioserver `/home/toki/sine_runs/Eeu/eleven_v2/publish_20261127/publish.log`, 44 min):
  `eri/runs/eeu/report.html` + 34 plates in `eri/runs/eeu/alignments/` (every report link matched to a file). The basic
  page `eri/runs/eeu_eleven_v2_run_20261127_124612.html` removed. Atelerix publish waits for the awk/speed comparison
  (it reads that run folder).
- Owner 2026-11-27, from plate eri_e2-4_top100 (Eeu): e2-4 has a longer version ending at a second poly-A. Checked: the
  pipeline's e2-4_extended row runs ~70 bp past the e2-4 poly-A; that piece = the 3' tail of e2-3longB (without longB's
  middle part). Owner: build e2-4long, ending at the second poly-A, in both species (agent, method of long A/B; work in
  therioserver /home/toki/sine_runs/{Ata,Eeu}/e24_long/). Also yes: satellite stage timing rerun python vs awk
  (/home/toki/tmp/sd_sattime/).
- Owner 2026-11-27: drop ERI-1 and ERI-2 (SINEbase) from the bank. They were in the bank only because I took the eri ten
  as they stood; they are near-copies of e1-1 (96.8 %) and e2-1 (93.8 %) and split those families by best hit (Eeu rule-1
  run: e1-1 92,361 / ERI-1 12,988; e2-1 504,072 / ERI-2 5,119). New bank `atelerix/bank9.fa` (bank11 without the two;
  sequences unchanged). Next runs: bank9 + e2-4long once the owner has seen its plates.
- awk/speed branch full Atelerix run (4d0990e; toy 0 FAIL, pytest 221 passed): therioserver
  `/home/toki/sine_runs/Ata/ten11_awkspeed/run_20261127_180213`, 2:36 (reference 2:19). Not byte-comparable: step 1 search
  differs run to run (ssearch36 clock seed, SINEderella docs/SPEEDUP_SSEARCH.md 5.2; already the rawhits differ). Per family
  the counts agree within 0.3 % (SINE within 47 copies; largest: e2-4 not_SINE 3,791 -> 3,897). No Atelerix old-old pair
  exists to show this is the usual spread. Identity of the awk scripts still to be shown on the reference run's own inputs.
- e2-4long built (agent; scripts eri/scripts/atelerix_e24_long.sh, eeu_e24_long.sh, e24_cut_at_second_polya.awk,
  e24_long_compare.sh): Atelerix 282 bp, Eeu 281 bp, 97.9 % identical, same end. Plates eri/alignments_pending/
  {aal,eeu}_e2-4_long.aln.fa, consensuses eri/e2-4long_aal_eeu.fa. Agent's method choice: set by an ssearch36 hit of the
  tail after the e2-4 end (exact tail words occur in only ~20 copies); ~70 % of e2-4 SINE copies carry the tail.
- Owner 2026-11-27: e2-4long plates "look ok".
- Owner 2026-11-27: keep both e2-4 and e2-4long; run both species. Banks `atelerix/bank10_aal.fa`, `atelerix/bank10_eeu.fa`
  = bank9 + that species' e2-4long (282 / 281 bp). Code 1ed8961 (/home/toki/SINEderella_1ed8961; toy + pytest once:
  therioserver `/home/toki/sine_runs/bank10_tests/`), THREADS 48 each, run side by side, PUBLISH=1 (plates for Tal
  eri/runs/aal_bank10 and eri/runs/eeu_bank10). Run folders therioserver `/home/toki/sine_runs/Ata/bank10/` and
  `/home/toki/sine_runs/Eeu/bank10/`, started 20:49 server time.
- Atelerix standard publish first stopped in step 6: report_profile.profile raised "SVD did not converge" on e1-4
  top100/rand100 (windows empty in every row gave NaN). Fixed in SINEderella 7603267 (those windows left out of the SVD;
  test with the plate; old vs new on 44 plates of both runs: 42 identical, the 2 failing ones now work). Report redone
  (SKIP_ALIGN, SKIP_STEP4) and published: `eri/runs/aal/report.html` + 34 plates in `eri/runs/aal/alignments/`; basic page
  removed. The bank10 runs use 1ed8961 (before the fix); their Atelerix report may stop the same way and be redone.
- Atelerix standard publish started 20:43 (1ed8961): log therioserver `/home/toki/sine_runs/Ata/ten11_nodash/publish_20261127/`.
- Owner 2026-11-27 (correcting my wrong "as agreed"): option 1 - port all random parts to awk with the tested MRG32k3a
  generator: satellite_screen null_b, continuation_check, length_variants; then full rerun comparisons (Ata, a bat run).

## 2026-11-28 — bank10 runs finished (e2-4 + e2-4long, both species)
- Eeu `therioserver:/home/toki/sine_runs/Eeu/bank10/run_20261127_205519` published (00:42). Ata
  `therioserver:/home/toki/sine_runs/Ata/bank10/run_20261127_205520` finished; its publish stopped on the known e1-4 SVD bug
  (code 1ed8961, before 7603267); report not redone yet.
- Adding e2-4long made composite_units label e2-3longB 281-349 as e2-4long (90 %), so rule 1 no longer skips it; that
  69-bp tail piece was searched again (Ata 432,862 hits).
- Against the rule-1 runs (Ata ten11_nodash, Eeu eleven_v2; per-family loci from step2 assignment_full + loci_verdict):
  Ata loci 1,896,746 -> 2,006,737 (+110k): SINE 793,779 -> 804,160, not_SINE 298,999 -> 416,098. Eeu 1,767,596 ->
  1,840,213 (+73k): SINE 742,241 -> 753,201, not_SINE 343,045 -> 422,992. The new not_SINE loci sit in e2-4long (Ata
  104,189, Eeu 74,842) and e2-3longB (not_SINE Ata 39,503 -> 89,881, Eeu 55,992 -> 108,012). Not yet checked that they
  are tail-only loci. e2-4 itself drops to ~5k loci (its copies now go to e2-4long).
- Check of the extra loci (script therioserver `/home/toki/tmp/newloci.sh`, beds in `/home/toki/tmp/newloci/`): bank10 loci
  that overlap no rule-1 locus: Ata 132,469, of which 128,119 lie on a hit of `searches/gen-pieces.part_e2-3longB__piece_281-349.bed`;
  Eeu 106,511, of which 95,021. Length median 69 / 70 bp (q10 60, q90 261 / 243; all loci median 245 / 237). Verdict
  not_SINE with reason "not assigned": Ata 121,530, Eeu 99,570. So they are the 69-bp tail-piece hits, as in ten11.
  SINE among them: Ata 4,855 e2-4long + 900 e2-3longB; Eeu 1,394 + 1,169 (not looked at).
- Owner 2026-11-28: yes, write a rule so the shared-tail piece is not searched; show it before any rerun. Control first
  (therioserver `/home/toki/tmp/units_tables2.sh`, 47 units tables of the rsi/rfe/hla/rda runs in `/home/toki/rhin/`):
  a rule "search a piece only if it covers >= 70 % of its unit" would drop e2-3longB 281-349 (24-25 % of e2-4long) but
  also the rsi r1-rescue head pieces (C11 1-80 and P1 1-80 = 31 % of r10_r8_P18del, P2 2-85 = 46 % of r8_83seqs;
  docs/PARTIAL_COPIES.md: the r1 rescue comes from these). So piece length / unit length cannot tell them apart. No code written.
- Owner 2026-11-28: option 1 (piece-only loci that step 2 does not assign are not counted as loci), check rsi first.
  Piece-only = loci overlapping no hit of a whole bank consensus (therioserver `/home/toki/tmp/pieceonly3.sh`, beds in
  `/home/toki/tmp/pieceonly/`). rsi_final (`/home/toki/rhin/rsi_final_20261102/run_20261101_235602`): 1,511 of 68,580 loci;
  281 assigned (181 SINE, 92 grey, 8 not_SINE), 1,133 rejected_low_bitscore, 97 no_unanimous. Head pieces C11 1-80 /
  P1 1-80 / P2 2-85: 107 / 106 / 92 assigned. Ata bank10: 109,198 of 2,006,736; 662 assigned (305 SINE), 108,536
  rejected_low_bitscore; the 281-349 piece alone: 129 of 108,429 assigned. Not yet checked that the 21 r1 loci are among
  the assigned ones.
- Owner asked why the extended-flank plates do not settle these copies. Found: rejected copies are on no plate (plates
  hold assigned copies). End extension groups loci by the label of the best hit (e2-3longB for piece hits): the group's
  5' side has 312,870 windows, the shared-10-mer bar is 6,258 windows, only 27 10-mers pass, 17,312 loci grew by median
  32 bp (`end_extension/ends_extension.tsv`). So no common sequence lies upstream of the ~108k tail-only loci; step 2
  scores them against every consensus and rejects them (rejected_low_bitscore). They stay in the locus list as not_SINE.
- r1 check (therioserver `/home/toki/tmp/r1check2.sh`, `r1check3.sh`): rsi_main_20261022 has 48 r1_9seqs loci, 21 assigned
  (12 SINE, 9 grey). All 21 have a locus in rsi_final; 20 of them are partial copies there (family_view/partial_copies.tsv),
  and loci_verdict.tsv lists those as rejected_low_bitscore / no_unanimous, not_SINE. 3 of the 21 are piece-only, so option 1
  judged by loci_verdict status alone would drop them. With partial copies kept: rsi_final piece-only 1,511 = 281 assigned
  + 771 partial + 327 below_stretch_threshold + 132 neither; 0 of the 21 r1 loci dropped. Ata bank10 has no
  family_view/partial_copies.tsv (no family step), so there all 108,536 unassigned piece-only loci would go.
- Owner 2026-11-28: drop below_stretch_threshold too; write the rule. SINEderella 5cd168a/b16c887/1c237a6 (main):
  `tools/piece_only_drop.sh`, run by verdict_chain.sh; docs/PARTIAL_COPIES.md last section. Checks: 13-case toy under
  mawk/gawk; rsi_final 459 dropped, all r1 loci kept; Ata bank10 108,536 dropped, 662 kept; toy pipeline 19 PASS, toy
  loci_verdict.tsv identical to main. Existing runs not changed yet.
- Owner 2026-11-28: apply the rule to the finished runs. therioserver `/home/toki/tmp/pod/pod_apply.sh` (code
  /home/toki/SINEderella_1c237a6; log `/home/toki/tmp/pod/apply.log`): originals kept as `loci_verdict.tsv.pre_piece_only`.
  Ata bank10 dropped 108,536 (kept 662 piece-only assigned), loci 2,006,736 -> 1,898,200; Eeu bank10 dropped 82,523 (kept
  331), 1,840,212 -> 1,757,689. Reports rebuilt (SKIP_ALIGN, SKIP_STEP4; plates hold SINE copies only, unchanged); Atelerix
  report now builds (SVD fix). Published `eri/runs/aal_bank10/` and `eri/runs/eeu_bank10/` (report + 31 plates each);
  index buttons point to them. The older pages eri/runs/aal and eri/runs/eeu are no longer linked.
- Owner 2026-11-28: removed the older pages eri/runs/aal and eri/runs/eeu (11-consensus runs ten11_nodash / eleven_v2);
  they stay in git history (before this commit). Current pages: eri/runs/aal_bank10, eri/runs/eeu_bank10.

Owner 2026-11-28: species names added to the title and heading of eri/runs/aal_bank10/report.html (*Atelerix albiventris*) and eri/runs/eeu_bank10/report.html (*Erinaceus europaeus*); hand edit of the published pages, a rebuild by publish_run.sh would not keep it.

2026-11-28: SINEderella ab17e90 adds SPECIES_NAME (report title + heading, saved as <run>/species_name.txt for rebuilds); both bank10 reports rebuilt by the tool with the names (identity check: no name = same page as 1c237a6, SINEplot off, after time/uuid normalisation) and replace the hand-edited copies.

## 2026-12-09 — Re-validation of E. europaeus subfamilies (eeu_bank10), track A step 1: array check

Owner 2026-12-09: e1-4 (420 assigned) and e2-2 (590) are not valid SINE subfamilies; study them as satellites
(correct consensuses + their link to the SINEs first, then TRF + satpipe), aim = satellite-masked genome before the
SINEderella re-run. Other 8 subfamilies: owner reads the subfam plates, observations go here, bank changes go to a new
bank11_eeu.fa (bank10 kept).

Step 1 (script `eri/scripts/eeu_arrays_step1.sh`, output therioserver `/home/toki/tmp/eeu_arrays/`): raw hits before the
satellite stage (`therioserver:/home/toki/sine_runs/Eeu/bank10/run_20261127_205519/genome.clean_step1/searches/gen-consensuses.clean.part_<Q>.bed.before_satellites`,
genome `therioserver:/home/toki/tmp/gymnure_keratin/genomes/EEU_pri.fa`), sorted, distance from each hit start to the
next hit start on the same contig (any strand). Control e1-2.

| | hits | <200 | 200-500 | 0.5-1k | 1-2k | 2-5k | 5-10k | >10k | in runs >=3 (step <=2 kb) | in runs >=10 | top distance bins |
|---|---|---|---|---|---|---|---|---|---|---|---|
| e1-2 (control) | 355,835 | 2.2 | 7.1 | 9.6 | 13.4 | 24.0 | 19.9 | 23.9 | 25.6 % | 0.3 % | 980-999, 170-219 |
| e1-4 | 711,794 | 0.2 | 13.1 | 15.8 | 20.4 | 27.6 | 14.4 | 8.5 | 49.3 % | 5.9 % | 270-319, 360-369 |
| e2-2 | 1,011,823 | 0.9 | 20.2 | 19.5 | 21.6 | 23.3 | 10.0 | 4.5 | 66.8 % | 13.7 % | 210-239, 280-309 |

SINEderella's own satellite stage removed only 11,412 e1-4 and 10,578 e2-2 hits (~1 %), and array_flag flagged no
family (e1-4 0 copies in arrays: computed on the 420 assigned copies only). Caveat: the raw hits of e1-4 / e2-2 include
copies of other families (shared pieces, composite map), so these numbers do not yet say which sequence forms the runs.
Unexplained: the control e1-2 has a peak at 980-999 bp spacing (2,293 + 2,167 hits).

### 2026-12-09 — satpipe requirements read before step 2 (owner: "read satpipe workflow carefully")
Source: CLsat_workflow (satpipe) origin/main 56287e5, `README.md`, `docs/config.md`, `lib/satpipe/st_02_trf.sh`,
`lib/satpipe/st_02b_large.sh`, `lib/satpipe/stages_registry.tsv`.
- A family is `families.<key>.consensus` = ONE monomer + `mono` = its length; every window derives from mono (3-copy
  tandem query, 2xMONO scan window). The 195/196 bp e1-4/e2-2 SINE consensuses are not monomers (step-1 spacing peaks
  ~270-320 bp e1-4, ~210-240 and ~280-310 bp e2-2).
- Stage 02 runs TRF (`2 5 7 80 10 50 2000`) only on scaffolds <= `finalisation.large_scaffold_bp` (50 Mb). Larger ones go
  to stage 02b: chunked TRF, and a candidate is kept only if `classify_candidates.py` matches it to a given family
  consensus. De novo discovery (stages 03-08: motifs of period 80-300, >= 10 copies, vsearch 0.9, plus strand by default)
  never sees them.
- EEU_pri.fa (`therioserver:/home/toki/tmp/gymnure_keratin/genomes/EEU_pri.fa`, the bank10 genome): 1,174 scaffolds,
  2,720.7 Mb; 21 scaffolds > 50 Mb hold 2,508.2 Mb = 92.2 %. So in a default satpipe run, satellites on the chromosomes
  are found only through correct family consensuses: wrong or missing monomers lose them silently.
- Known traps (apple run, memory apple-minisat-satpipe): schema needs >= 1 family; a dummy family changes stage-03
  monomerize seeds and 02b classification; stages 06-08 cluster plus strand only (discovery.strand: both exists).
Step 2 (array hits -> monomer) stopped after its first part (formats checked, no output used) until the owner picks the route.

### 2026-12-09 — route 1 (owner): how to get the >50 Mb chromosomes into satpipe discovery; code check
Source: CLsat_workflow origin/main 56287e5 `lib/satpipe/st_02_trf.sh`, `lib/satpipe/st_02b_large.sh`,
`satpipe/stages/06_catalogue_finalize/85mb_recovery/run_chunked.sh`, `satpipe/stages/01_discovery_clustering/Step3.sh`.
- Raising `finalisation.large_scaffold_bp` above the largest chromosome (NC_080162.1, 210,889,723 bp) makes stage 02 run
  plain TRF on whole chromosomes with NO timeout; the published run documents a telomeric (TTAGGG)n tail on which TRF
  never ends (why run_chunked.sh has timeout + bisection). Risk of a hung stage.
- `inputs.trf_dat` (a ready .dat per genome) is linked and read whole by Step 3, but chunked TRF output
  (`scaf.trf.dedup.dat`) cannot be given as is: (1) it has no `Sequence:` lines (Step 3 takes the scaffold name from
  them), (2) run_chunked.sh calls TRF with `-ngs`, which appends flank fields. Test on EEU NC_080162.1:20,000,001-20,300,000
  (therioserver `/home/toki/tmp/eeu_trffmt/`, trf of env sinederella): `-h` rows have 15 fields, `-ngs` rows 16-17, same
  285 rows; Step 3 reads the motif as field NF-1 and the array as field NF, so on -ngs rows it would read the flanks.
  The first 15 fields are identical in both.
- If inputs.trf_dat is given, stage 02b still runs on scaffolds above the threshold (classification against families).
- therioserver satpipe clone `/home/toki/satpipe_toy/repo` is at 73f6d81, behind origin/main 56287e5.

### 2026-12-09 — satpipe chunked discovery: tests passed, full EEU discovery run started (owner: autonomous mode)
- satpipe (CLsat_workflow) branch `discovery-large-chunked` (343098f, header fix 0af02a5): new key
  `discovery.large_scaffolds: chunked` (default `skip` = published behaviour). Large scaffolds are TRF-scanned in chunks by
  stage 02 and their calls go into trf/<code>.dat, so de novo discovery sees the chromosomes.
- Tests (therioserver `/home/toki/satpipe_eeu/`; record in CLsat_workflow HANDOFF.md 2026-12-09): toy main vs branch default
  byte-identical through locus_master; toy chunked = same motifs, centroids and catalogue; EEU NC_080181.1 (58.5 Mb) plain vs
  chunked: 49,293 TRF rows shared (+3 chunked-only, no motif rows), 53/53 Step-3 motifs identical.
- Full run: therioserver `/home/toki/satpipe_eeu/eeu_full/` (config eeu.yaml, log run.log, PID 4182232), genome EEU_pri.fa,
  `--to 08_cross` (stops before the curated family table). Families E14 (e1-4, 195 bp) and E22 (e2-2, 196 bp) are
  placeholders: satpipe needs >= 1 family; they enter only seed splitting of monomerized motifs and the stage-8 reference
  prepend. discovery.strand both (my choice: the apple run split a family with plus-only clustering).

### 2026-12-09 — e1-4 / e2-2 versus satellites: result of the full chunked satpipe discovery (stages 02-08)
- Run therioserver `/home/toki/satpipe_eeu/eeu_full/run` (satpipe 0af02a5, 33 min, 2,138,271 TRF calls genome-wide incl.
  the 21 chromosomes): 2,055 Step-3 motifs (period 80-300, >= 10 copies), 655 after the simple-repeat filter, 75 stage-8
  clusters. No discovered monomer matches e1-4 or e2-2: the only centroids that do are the two prepended placeholders
  (clusters 0, 1, size 1); 13 of 75 clusters hit any SINE (mostly e1-2). Script `/home/toki/tmp/t4_sine_link.sh`, output
  `eeu_full/sine_link/`.
- Raw search hits (bank10 step 1, `.bed.before_satellites`; names `NC@U@...` translated to `NC_...`) >= 50 % inside any TRF
  array: e1-4 1.10 %, e2-2 0.71 %, control e1-2 1.59 % (`eeu_full/lost/`, script `/home/toki/tmp/t6_a.sh`). So the step-1
  "runs" of hits 200-300 bp apart are mostly not TRF-detectable arrays. Of the hits in arrays with period >= 80, e1-4/e2-2
  sit mostly in period 250-349 (5,081 / 4,442), e1-2 in >= 700.
- TRF rows period 150-700 holding e1-4/e2-2 hits: 4,253 (4,156 regions, 2.84 Mb), 4,104 of them < 3 copies = mostly two
  neighbouring SINE copies, not satellites. >= 5 copies: 36 rows, 30 regions, 448,635 bp (385 kb of it one 177-bp array
  NC_080169.1:42,003,637-42,388,352, 70 % TRF identity, unit without a SINE hit at E <= 1e-5). In all SINE-matching units
  the best consensus is e2-1, e2-3longA or e2-4(long) (80-96 %); e1-4 and e2-2 are only lower cross-hits (66-81 %).
  Examples: NC_080173.1:94,916,577-94,918,486 = 7 tandem e2-3longA copies (96.2 % over 272 bp); NC_080162.1:22,731,011-
  22,737,550 = 233-bp e2-1-like unit x 28 (TRF 99 %). Script `/home/toki/tmp/t7_arrays.sh`, `t8_multi.sh`; `eeu_full/sat300/`.
- Alignment for the owner: `eri/alignments_pending/eeu_e14e22_sat_units.aln.fa` = 25 units (of the 36, those with an e2 hit),
  each oriented and rotated so the unit position matching SINE position 1 is first, + e1-4, e2-2, e2-1, e2-3longA,
  e2-4long (mafft --localpair --maxiterate 1000). Script `/home/toki/tmp/t10_aln.sh`.
- Bug of mine found and fixed in the run: chunk TRF files under trf/ made Step 3 write 109 stray chunk_*.fa motif files
  (not used by stage 04+). Fixed in satpipe 33b2484 (work files in trf_chunked/); rerun `eeu_full2` running to confirm the
  same centroids.
- Rerun with the fixed code (therioserver `/home/toki/satpipe_eeu/eeu_full2/run`, satpipe 33b2484): centroids md5 7aeb7770...
  identical, trf/eeu.dat, motifs, clean motifs and cross_species.uc byte-identical, no stray chunk files. Removed my old
  chunk work dir `eeu_full/run/trf/eeu.chunked` (6.2 GB); the analysis files in eeu_full/ (lost/, sat300/, sine_link/,
  run/trf/eeu.dat) stay (571 MB). eeu_full2 = 6.6 GB, almost all `run/trf_chunked/` (chunk copies of the chromosomes).

### 2026-12-09 — owner decisions: mask both satellite sets; drop e1-4 and e2-2 from bank11
- `eri/atelerix/bank11_eeu.fa` = bank10_eeu.fa (md5 520b7507..., same as therioserver /home/toki/sine_runs/Eeu/bank10/bank10.fa)
  without e1-4 and e2-2: e1-2 e1-3 e1-1 e2-4 e2-1 e2-3longA e2-3longB e2-4long. Plate observations (track B) may change it further.
- Satellite mask run started: therioserver `/home/toki/satpipe_eeu/satmask/` (script `/home/toki/tmp/t11_mask.sh`, PID 140093,
  satpipe ec194d3): families = the 73 centroids of eeu_full2 clusters 2-74 (F02..F74; clusters 0/1 = placeholders dropped),
  TRF input = eeu_full2/run/trf/eeu.dat, family table derived from stage-8 UC (each family's reference cluster), run to
  stage 12 (MASTER = expanded arrays). Mask = MASTER + the 30 SINE-derived multi-copy arrays (sat300/multi5.tsv), merged;
  hard-masked copy `satmask/EEU_pri.satmask.fa`.

### 2026-12-09 — hedgehog subpage (owner request)
- `hedgehogs.html` (https://toki-bio.github.io/Tal/hedgehogs.html): all four Erinaceidae genomes (eri/eeu, aal, ava, svk),
  a satellite section (step status, mask slot, viewers, table of the 36 SINE-derived TRF arrays), and a slot for the
  owner's plate observations. Built by `eri/scripts/build_hedgehogs_page.py` from `eri/satellites/` (copies of
  therioserver `/home/toki/satpipe_eeu/eeu_full/sat300/{multi5,best_e2}.tsv`, `eeu_full/sine_link/sine_link.tsv`,
  `eeu_full2/run/cross/cross_species_centroids.fa`); the mask numbers appear when `eri/satellites/mask_summary.tsv` exists.
- index.html: the Erinaceidae section is now a short card linking to the subpage; button added to the cross-species bar.

### 2026-12-09 — satellite mask run finished (therioserver `/home/toki/satpipe_eeu/satmask/`, script `/home/toki/tmp/t11c.sh`)
- 47 families (73 centroids minus 5 duplicates and 21 with no members besides their own reference), stage 12 MASTER:
  303 loci, 995,843 bp. SINE-derived arrays: 30 regions, 2 of them overlap MASTER. Merged mask `satmask.bed`: 334 regions,
  1,436,172 bp = 0.053 % of 2,720,683,831 bp (lengths 798 / median 1,530 / max 384,716 bp).
- Masked genome `therioserver:/home/toki/satpipe_eeu/satmask/EEU_pri.satmask.fa` (+ .fai): N 752,000 -> 2,188,172;
  the difference equals the mask bp. Numbers on hedgehogs.html from `eri/satellites/mask_summary.tsv`.

### 2026-12-09 — owner: re-run with bank11 on the masked genome (started 14:4x server time)
- therioserver `/home/toki/sine_runs/Eeu/bank11/` (script `eri/scripts/eeu_bank11_run.sh` = its run.sh, PID 218402, log
  pipeline.log). Genome `/home/toki/satpipe_eeu/satmask/EEU_pri.satmask.fa`, bank `bank11.fa` (md5 b91fbe6f..., 8 consensuses).
- Code SINEderella ab17e90 = main (bank10 code 1ed8961 + the SVD fix, the piece-only drop rule that was applied to bank10
  afterwards, species name, docs); fresh clone `/home/toki/SINEderella_ab17e90`, toy + pytest before the run, run only if
  both pass. THREADS 48, PUBLISH=1, plates for `eri/runs/eeu_bank11/`.

### 2026-12-09 — mask too small; owner: wider mask (option 1), re-run relaunched
- Check (therioserver `/home/toki/tmp/p6_mask_cov.sh`): of 6,664,134 bank10 raw hits, 355 lie >= 50 % in the satpipe mask, 52,208
  in TRF arrays it does not cover (TRF arrays of any period cover 131 Mb). Owner chose option 1: mask every TRF array with
  period >= 80 bp and >= 5 copies (keeps neighbouring SINE pairs), plus the satpipe mask.
- First re-run stopped during its tests (PID tree 218402/233341/281725; folder `/home/toki/sine_runs/Eeu/bank11/`, marked STOPPED).
- Wide mask (`/home/toki/tmp/p9_mask2.sh`, folder `/home/toki/satpipe_eeu/satmask2/`): 4,764 TRF rows (eeu_full2 trf/eeu.dat;
  period 80-149: 3,681 rows 6.36 Mb; 150-299: 895, 3.58 Mb; 300-699: 129; 700-1499: 50; >= 1500: 9) + satmask.bed, merged
  3,793 regions, 8,995,658 bp (0.331 %). EEU_pri.satmask2.fa N 752,000 -> 9,747,658 (difference = mask bp). bank10 raw hits
  inside: e1-1 101, e1-2 145, e1-3 128, e1-4 782, e2-1 403, e2-2 275, e2-3longA 800, e2-3longB 276, e2-4 792, e2-4long 166
  (3,868 in all). Most hits in TRF arrays sit in arrays with < 5 copies or period < 80, which this definition keeps.
- Re-run relaunched: `/home/toki/sine_runs/Eeu/bank11w/` (PID 284137; script eri/scripts/eeu_bank11_run.sh), same code ab17e90,
  bank11, genome EEU_pri.satmask2.fa; tests first.

### 2026-12-09 — bank11w run finished; its hit counts are disturbed by an ssearch36 list cap (not the mask)
- Run therioserver `/home/toki/sine_runs/Eeu/bank11w/run_20261209_145133` DONE 16:39 (1 h 48 min, rc 0). Assigned: e2-1 451,166,
  e2-3longA 443,780, e2-3longB 180,439, e1-2 102,865, e1-1 102,271, e2-4long 91,403, e1-3 55,516, e2-4 3,550. Loci 1,735,826:
  SINE 747,297, grey 660,177, not_SINE 328,352 (bank10: 1,757,689; 753,201 / 664,019 / 340,469). Satellite screen still
  flags kind-A arrays in every family (1,324 loci; bank10 1,927) and excludes them itself.
- Anomaly: raw e2-1 hits 1,252,685 (bank10) -> 1,190,977; 65,047 bank10 e2-1 hits (median 189 bp, ~200 bits) have no e2-1 hit,
  spread ~5 % over every chromosome, and the mask holds only 403 of them. Same per-query cuts (63.9 bits) in both runs.
  At NC_080162.1:61,547-61,715 bank11w has no hit of any family.
- Cause (therioserver `/home/toki/tmp/p19_cap.sh`, `p20_cap.sh`, folder `/home/toki/tmp/capcheck/`): sear's ssearch36 call has
  no -b, so ssearch36 lists only part of the windows with a hit, and which ones changes between runs. Same command, same
  unmasked part 1 (68,045 windows): e2-1 hits in 45,078 windows, then 36,741 on repeat (max E 6.2e-08 both, far below -E 1e-6).
  With -b 200000: unmasked 45,157, masked 45,138 windows (19 apart). So high-copy families lose a random share of hits in
  every SINEderella run (bank10 included); bank10 vs bank11w differences are mostly this noise, not the mask or the bank.
- Not published yet: report and plates copied to eri/runs/eeu_bank11/ locally (uncommitted), pending the owner's decision
  on fixing sear (-b) and re-running.

### 2026-12-09 — owner: fix sear and rerun (A)
- Cause found in ssearch36: it keeps at most 60,000 (sequence, strand) results (MAX_BEST); when full it drops the weakest
  quarter, at random under threads. sear's 20 parts of EEU have ~68,000 windows each, so every search overflowed.
  -b (first attempt, 8da3fe0) was wrong: it limits hit lines, cut secondary HSPs and stayed random.
- Fix SINEderella 7f18c5e + docs b9228fc (main): banks over 25,000 sequences are searched in pieces (SEAR_MAX_SEQS). Checks
  (therioserver /home/toki/tmp/p24_seartest.sh, p25.sh): EEU part 1, e2-1: hits in 54,874 windows in two runs, identical
  output (earlier runs: 36,741-45,321 windows); masked vs unmasked genome part 1: 24 windows differ (the mask); sear on
  NC_080181.1 (58.5 Mb, parts < 25,000) byte-identical to ab17e90. Docs: SINEderella docs/REPRODUCIBILITY.md last section.
- Every earlier SINEderella run on a genome > ~1 Gb lost a random share of hits (bank10 included), most in high-copy families.
- bank11w run (`/home/toki/sine_runs/Eeu/bank11w/`) not published; rerun started: `/home/toki/sine_runs/Eeu/bank11c/`
  (PID 2093082, code b9228fc, bank11, EEU_pri.satmask2.fa, toy + pytest first). Script eri/scripts/eeu_bank11_run.sh.
- bank11c step 1 (tests passed 17:58: toy 0 FAIL, pytest 207 passed; searches 17:59-19:28): raw hits, broken bank11w -> fixed
  bank11c: e1-1 269,081 = 269,081; e1-3 304,467 = 304,467; e1-2 355,767 -> 389,867; e2-1 1,190,977 -> 1,358,225;
  e2-3longA 823,799 -> 857,674; e2-3longB 290,502 -> 300,604; e2-4 1,223,400 -> 1,305,883; e2-4long 408,029 -> 440,566.
  Families with fewer hits per part are unchanged; the high-copy ones gain 3-14 %. Satellite stage removed 28,844 of
  1,896,946 merged intervals.

### 2026-12-09 — bank11c finished (20:15 server time, 2 h 17 min, rc 0); published `eri/runs/eeu_bank11/`
- Run therioserver `/home/toki/sine_runs/Eeu/bank11c/run_20261209_175858` (SINEderella b9228fc, bank11, EEU_pri.satmask2.fa).
  Assigned: e2-1 459,998; e2-3longA 444,574; e2-3longB 180,709; e1-1 102,209; e1-2 100,742; e2-4long 93,119; e1-3 55,462;
  e2-4 3,668. Loci 1,794,521: SINE 755,450, grey 661,050, not_SINE 378,021 (per subfamily: eri/runs/eeu_bank11/verdict_summary.tsv).
- Satellite screen still finds 1,665 kind-A arrays of SINE units (e2-1 697, e2-4 347, e2-3longA 244, e1-2 184, ...) and removes
  them itself; kind-A rows published as eri/runs/eeu_bank11/satellites/loci.kindA.bed (full loci.bed, 23 MB, mostly kind B,
  stays on the server).
- Published: report + 31 plate files (all 27 linked plates present); hedgehogs.html now points to bank11 (bank10 kept as
  the earlier run), steps 4-5 done, subfamily table, satellite viewer link.
- Live check (headless Chrome): report and satellite viewer load (1,665 kind-A loci). 1,318 of the 1,665 arrays have a unit
  < 80 bp (outside the mask definition); largest NW_026647672.1:78,568-169,167 = 1,214 x a 75-bp unit = e2-1 positions
  123-185 (also matches e2-3longB/e2-4/e2-4long). SINEderella's satellite stage removes these loci itself.

### 2026-12-09 — owner: merge the satpipe branch, delete the chunk files
- CLsat_workflow main fast-forwarded to `discovery-large-chunked` (ec194d3; was 56287e5).
- Removed therioserver `/home/toki/satpipe_eeu/eeu_full2/run/trf_chunked/` (6.2 GB, 4,077 chunk files; no process running,
  not read by the mask runs). eeu_full2 now 342 MB; its TRF table `run/trf/eeu.dat` (the masks' input) is kept.

### 2026-12-09 — GLM audit of today's findings, satpipe chunked mode and the sear fix (owner request)
- Six glm.js tasks, verification C:\work\glm-harness\audit_eri_20261209\VERIFIED.md (all GLM output checked against code or data).
- Confirmed in the FASTA36 source: MAX_BEST 60,000 (sequence, strand) results, weakest quarter dropped when full.
- REAL, fixed (SINEderella f552308, main): ssearch_bank returned 0 even if ssearch36 failed in a piece; SEAR_MAX_SEQS not
  validated. Tests: failing ssearch36 -> rc 3; whole vs 3 pieces on one part: 3,699 rows, identical. bank11c step-1 logs have
  no errors (that run was not affected).
- satpipe chunked: conversion, order, coordinates, default path confirmed. A scaffold with pieces TRF cannot finish is only
  recorded (unscanned.tsv), the stage still succeeds (inherited from run_chunked.sh); did not happen in the EEU run.
- Corrections to this log: the satpipe mask (334 regions) = 303 MASTER loci + 30 SINE-derived arrays + 3 motif regions of
  family-less clusters, 2 overlaps merged. SINEderella's own satellite stage removed 1.6 % of e1-4 hits (11,412 / 711,794)
  and 1.05 % of e2-2 hits (10,578 / 1,011,823), not "~1 %" each. The 1,665 kind-A rows of bank11c merge to 1,661 regions.
- hedgehogs.html: unit and consensus counts of the unit alignment now read from the alignment file.

## 2026-12-09 Longer flanks for primer design: Eri1-2 and Eri2-1

Owner asked for longer flanks around two copies (to place primers outside the repetitive gaaa region).
Script `eri/primers/flanks_extract.sh` (run on therioserver, `samtools faidx` on
therioserver:/home/toki/tmp/gymnure_keratin/genomes/EEU_pri.fa, genome soft-mask case kept, minus strand reverse-complemented).
- `eri/primers/flanks_1000.fa`: +-1000 bp; `eri/primers/flanks_1000_marked.fa`: same, the owner's pasted copy in [ ].
  Check: each pasted sequence occurs exactly once, at position 952 (Eri1-2) and 951 (Eri2-1).
- Eri2-1 (NC_080174.1:4079332-4079527, minus): soft-masked 393-1542 of the 2,196-bp region; unmasked sequence 1-392 and 1543-2160.
- Eri1-2 (NC_080166.1:97090663-97090844, plus): the whole +-1000 region is soft-masked; the flanks read as a LINE-1 body.
  Widened to +-5 kb (`eri/primers/flanks_e12_5000.fa`, script `flanks_wide_e12.sh`): nearest unmasked runs >=20 bp are
  1-270 (left, ~4.7 kb from the SINE at 5001-5182) and 7925-7987 onwards (right, ~2.7 kb away).

## 2026-12-10 Plain FASTA for primers: eri/primers/eri_primer_regions.fa
Owner asked for the two copies as plain FASTA, flanks extended to less repetitive sequence (script eri/primers/primer_regions.sh,
therioserver, EEU_pri.fa, soft-mask case kept). Eri1-2 = NC_080166.1:97084463-97094580(+) (10,118 bp; copy at 6152-6452;
nearest unmasked runs: 1-421 and 795-1470 left of the copy; on the right only short runs (<= 191 bp) from 9125 to 10118).
Eri2-1 = NC_080174.1:4078332-4080527(-) (2,196 bp, copy at 951-1265; unmasked 1-392 and 1543-2160). Check: each pasted copy occurs once.

## 2026-12-10 xrep2 tandem check of bank11c (owner yes)
Question: does a fast all-period tandem mask find array copies that SINEderella's satellite stage left in? Script
therioserver:/home/toki/tmp/p10_x3.sh, work dir therioserver:/home/toki/tmp/xrep_bank11c/ (tandem.bed, t5.bed, copies.bed, inside.bed).
xrep2 (knowlege methods/exact-repeat-masking/xrep2.c) --tandem-only -p 32 on the run's genome.clean.fa
(/home/toki/sine_runs/Eeu/bank11c/run_20261209_175858): 16.3 s, 4.6 GB, 1,154,105 arrays; 922,711 with >= 5 units (58.5 Mb).
Copies from step2/step2_output/loci_verdict.tsv counted inside when >= 50 % of the copy overlaps such an array:
| verdict | copies | inside | % |
| SINE | 755,450 | 538 | 0.071 |
| grey | 661,050 | 1,426 | 0.216 |
| not_SINE | 378,021 | 559 | 0.148 |
SINE-verdict copies inside, by array period: < 20 bp 441 (microsatellites), 20-79 bp 89, 80-149 bp 1, 150-399 bp 7.
Conclusion: the satellite stage already removes nearly all array copies; pre-masking with xrep2 would remove 2,523 copies
(0.14 %). Not examined: the 97 SINE copies in arrays of period >= 20 bp (possible gaps of the satellite stage).

## 2026-12-10 The 97 SINE copies inside xrep2 arrays (period >= 20): alignments + TRF check
Folder eri/runs/eeu_bank11/alignments/xrep_arrays/ (scripts build_xrep_arrays.sh, trf_check.sh, trf_sides.sh; server work dir
therioserver:/home/toki/tmp/xrep_bank11c/). One alignment per subfamily: bank11c consensus + each copy with 300-bp flanks
(copy strand, mafft --localpair --adjustdirection); header = copy | xrep2 array span in the piece | period | units.
- All 97 xrep2 arrays extend beyond the copy (sel_class.tsv). But patched TRF (2 7 7 80 10 50 2000) on the same regions sees
  an array of >= 5 copies over >= 50 % of the copy for 1 of 97 only (e2-1 NC_080166.1:3557548-3557816, period 40, 7.3
  copies, 292 bp = the copy itself). TRF arrays (period >= 20, >= 5 copies) within the 300-bp flanks: both sides 1, one side
  32, none 64 (sides97_300.tsv). Example: NC_080171.1:124,033,280-124,037,368 = one xrep2 row (period 30, frac 0.65) but one
  2,465-bp TRF array that stops before the e1-1 copy.
- So no gap of SINEderella's satellite stage here: xrep2 bridges array calls across inserted sequence (its frac column < 1
  marks this). The copies are SINEs next to (32) or inside (1) satellite arrays, or in neither (64).

### 2026-12-10 — why bank11c copies are grey (owner: "probably tandems, check out")
- All 660,919 grey copies (plus 131 "untestable") have the reason "flanks masked (repeat), not testable": stage 9's genome-wide
  20-mer mask leaves fewer than 50 unmasked bp in a proximal 150-bp flank (docs/VERDICTS.md, flankscan fs9).
- Tandem test, 150-bp proximal flanks, >= 50 % of either flank covered (work dir therioserver:/home/toki/tmp/grey_bank11c/,
  scripts /home/toki/tmp/grey_g3.sh, grey_g4.sh):

| flank covered by | grey (661,050) | SINE (755,450), control |
|---|---|---|
| xrep2 tandem rows (any) | 21,104 (3.2 %) | 3,132 (0.4 %) |
| xrep2 tandem rows, ident >= 0.95, >= 5 units | 15,669 (2.4 %) | 1,246 (0.2 %) |
| another copy of the 8 subfamilies (any verdict) | 352,824 (53.4 %) | 110,372 (14.6 %) |
| N (satellite mask) | 793 (0.12 %) | 83 (0.01 %) |
| neither tandem nor a copy | 293,371 (44.4 %) | 642,441 (85.0 %) |

- xrep2 misses short and impure arrays, so patched TRF (`2 7 7 80 10 50 2000`, rows >= 3 copies) was run on 2,000 random
  "neither" grey and 2,000 "neither" SINE copies, copy +- 450 bp: TRF over >= 75 bp of a flank in 75/2000 grey (3.8 %) and
  7/2000 SINE; over >= 20 bp in 413/2000 grey, 128/2000 SINE (short microsatellite stretches, not the whole flank).
- So tandems explain about 5 % of grey copies (xrep2 3.2 % + about 3.8 % of the 44 % rest). About half the grey copies sit next
  to another copy of the same SINE bank (SINE in SINE / SINE clusters); the remaining ~44 % have high-copy 20-mers that are
  neither tandem nor one of our SINEs - most likely other interspersed repeats (LINE, LTR, other SINEs); not tested, no
  repeat annotation used.

### 2026-12-10 — grey copies next to other copies: insertion into older A-tails (owner: "preferential insertion or...?")
Work dir therioserver:/home/toki/tmp/grey_bank11c/ (scripts /home/toki/tmp/grey_nb.sh, grey_nb2.sh, grey_nb3.sh, grey_nb4.sh).
All 1,794,521 bank11c copies, nearest other copy (bedtools closest -N), against the same copies shuffled within their
chromosomes outside N runs (seed 7). Gap 1-50 bp: grey 43.2 % real vs 4.8 % shuffled; not_SINE 20.4 vs 4.7; SINE 8.9 vs 4.7.
(Overlaps are rarer than shuffled because step 1 merges overlapping hits; the shuffle is not a control for overlaps.)
- 236,753 pairs with a 1-50 bp gap: same strand 179,570 (76 %), tail to tail (3' ends facing) 33,332 (14 %), head to head
  23,851 (10 %; 13,958 of them at 31-50 bp, only 2,110 at 1-10 bp). Random orientation would give 50/25/25.
- Gap sequence read on the strand of the copy whose 3' end faces it: same strand A 0.45-0.48, T 0.26-0.27 (11-50 bp gaps);
  tail to tail A 0.40, T 0.40; head to head 0.36/0.36; random 30-bp windows A 0.29, T 0.29. So the gap is A-rich tail.
- Age (sim_scores.tsv column 4, similarity to consensus): in same-strand pairs <= 50 bp apart the downstream copy (after the
  A-rich gap) is closer to its consensus in 55.8 % of 115,777 pairs (same subfamily 56.1 % of 25,764); controls: opposite
  strand 50.5 %, pairs 500-2000 bp apart 49.7-49.9 %.
- Subfamily pairs are not one fixed dimer: both orders occur (e2-1 -> e2-3longA 17,210; e2-3longA -> e2-1 11,366;
  e2-1 -> e2-1 15,469), roughly by abundance.
- Reading: most of these pairs are a younger copy inserted into, or right next to, the A-rich tail of an older copy
  (tails face each other or the A-rich gap precedes the second copy; the second copy is younger more often than chance).
  Not tested: target-site duplications across the junction, alignments of example pairs.
- 2026-12-10 example alignment (owner yes): 50 random e2-1 -> e2-1 same-strand pairs (gap 1-50 bp) of 9,653, region
  first copy -50 bp .. second copy +50 bp on the pair's strand, with the e2-1 consensus written twice on top, mafft --localpair:
  eri/runs/eeu_bank11/alignments/sine_pairs/pairs50.aln.fa (headers: coordinates|gap|verdict and sim of 1st and 2nd|which is
  younger; table pick50.tsv; script build_pairs50.sh). Over all 9,653 e2-1 -> e2-1 pairs the second copy is younger in 60.1 %;
  in this sample of 50 in 23 (46 %). Verdicts of the 9,653: grey/grey 6,456, grey/SINE 1,359, SINE/grey 1,179, SINE/SINE 493.

## 2026-12-12 Exact query-word prefilter recall on bank11c copies (owner: "yes, run the recall test on hedgehog copies")
kscan.c (knowlege methods/exact-repeat-masking/sine_prefilter/) on genome.clean.fa with the 8 bank11c consensuses, k = 12-32; truth = all
1,794,521 copies in step2_output/loci_verdict.tsv. Copies with >= 1 exact hit: k = 12 95.7 %, k = 16 81.6 %, k = 20 65.7 %, k = 24 49.9 %,
k = 32 29.0 % (k = 32: 94 % of sim_ratio 0.8-0.9, 5.5 % of < 0.5). 75 % of 2.5-kb windows contain a copy, so a window prefilter saves
little here (k = 12, >= 3 hits passes 89.5 % of windows). Record: knowlege sine_prefilter/README.md (4c16a4e); run therioserver:/home/toki/tmp/sine_prefilter/.

- 2026-12-13 hedgehog SINE search speed (knowlege methods/exact-repeat-masking/sine_prefilter/README.md): 12-mer diagonal prefilter must keep 53 % of the genome for 97.4 % of copies (<= 2x saving); on chromosome NC_080169.1 against ssearch36 (139 s): fasta36 k6 9.8 s / 0.923, LAST 0.68-0.73, minimap2 swapped 0.57, minimap2 -x sr 0.0001.
- 2026-12-13 `sear --mode fast` on hedgehog chr NC_080169.1 (knowlege sine_prefilter/README.md): regular 209 s 75,175 loci; fast 161 s keeps 92.4 % (the -z 1 rescue returns ~0 hits on windows dense with the query family); rescue at -z 11: 204 s, 98.2 %. Fast mode gives nothing on the hedgehog; branch only, no run affected.
- 2026-12-13 ssearch36 cost split, same chromosome: scores only 10.3 s vs alignments 139.1 s (810,948 rows): 93 % is the scalar re-alignment of hits, so SWIPE/Parasail/GPU scan can save <= 7 %.
- 2026-12-13 window size, same chromosome: 1 kb/300 bp 94.1 s vs 2.5 kb/500 bp 139.0 s, T2 0.9999, keeps 99.83 % of 2.5-kb loci (+1,608 new, unchecked); 1 kb/500 bp 131 s, no gain.
- 2026-12-13 vs real sear geometry (3 kb/1 kb overlap, 190 s): 1 kb/400 bp 116 s, keeps 99.89 % of loci, adds 1,824; extra loci 88 % pass when searched alone (control 99.9 %): ssearch36 repeat_thresh grows with window length and drops weaker second copies; production misses ~2 % per chromosome.
- 2026-12-13 CORRECTION (real sear, SINEderella branch sear-window-size, docs/WINDOW_SIZE.md): with cuts held equal 1-kb windows reproduce 3-kb loci 99.99 % (+21), 1.64x faster; the +1,824 and the repeat_thresh cause do not hold for sear (loose e_cut_r at 3 kb recovers none). sear per-query cut moves 2-6 bits with window size and genome region (2 bits = 5 % of a family).

- 2026-12-13: sear branch sear-window-size: optional SEAR_PARTS_DIR keeps the 20 window parts in RAM (commit 6cb69c0); contig test identical to main in all cases, /dev/shm cleaned by sear and by step 1 (SINEderella docs/WINDOW_SIZE.md). Agent on sear testing practices started (knowlege sine_prefilter/agent_brief_sear_testing_practices.md).
- 2026-12-13: sear 1-kb vs 3-kb windows: whole-genome losses (99.94 %) are hits exactly at the 0.1-bit cut (ssearch36 -z 3 bits shift 0.1 with window length). Round-up cut: 99.995 % but -0.28 % loci; raw-SW-score cut (from BTOP): ties gone at no cost on the chromosome (SINEderella docs/WINDOW_SIZE.md).
- 2026-12-13: sear raw-score cut implemented in branch sear-window-size (SEAR_CUT_SCORE=raw, bd49490/7c6f025, default bits). Chromosome: default mode = main (8/8); raw mode keeps all 76,079 main loci, +523 hits e1-1 at 58.7 bits (raw fit one raw step lower than bit fit); 1k vs 3k 99.993 % both modes; raw mode 1.26x (3 kb) / 1.39x (1 kb) slower, one run under load (SINEderella docs/WINDOW_SIZE.md, 15d1311). Cut-rule comparison launched (therioserver /home/toki/tmp/sear_cutrules, PID 1091510).
- 2026-12-13: sear cut-rule comparison, chromosome, raw score, 8 queries x 8 replicates (SINEderella docs/WINDOW_SIZE.md): part1/spread 2k/10k/median-of-5 all move 1.4-6 bits (e1-1 loci up to 15 %); cause = estimator cut = q80 + 3.99(q95-q80) on whole-number scores, not sampling; fixed E 1e-10 is stable but drops 15-27 % of e1 loci; planted recall cannot rank the rules (identity gate decides). Control 8/8. Smoother estimator = owner decision.
- 2026-12-13: sear raw-mode timing, 3 rounds, chromosome, 8 queries: 3 kb 272 vs 342 s (1.26x), 1 kb 202 vs 277 s (1.37x); CPU only +2-4 %, extra ~9 s per query is serial (likely the awk BTOP scoring); repeats identical (SINEderella docs/WINDOW_SIZE.md).
- 2026-12-13: sear smoother cut fits (SINEderella docs/WINDOW_SIZE.md): mean cut range over 8 queries current 3.75 bits; least squares on 10,000 spread windows 1.66 (e1-1 loci change 15.2 % -> 2.1 %); with 2,000 windows smooth fits barely help. CORRECTION of the cut-rule entry: the spread is estimator coarseness AND sampling noise, not estimator alone. Control 288/288. Adoption = owner decision.
- 2026-12-13: ChatGPT + Qwen + GLM reviews of sear update 2 checked (knowlege sine_prefilter/REVIEW_CHATGPT_QWEN_UPDATE_2.md): overlap rule corrected to >= 1.6L - s (0.6L full-length, 0.8L shortest accepted); Qwen single-hit score floor refuted on data (9,215/14,618 e1-1 loci below 1.48L raw; identity excludes gaps or merge mixes max columns, open); 8 proposed tests listed, none run.
- 2026-12-13: sear test 1: ssearch36 -m 8 identity = M/(M+X), gap columns excluded (345/345 hits); every sampled e1-1 locus below 1.48L raw (298) rests on one hit passing both filters (raw 92-235), so sear 65 % identity rule ignores gaps; design question for owner (knowlege REVIEW_CHATGPT_QWEN_UPDATE_2.md).

- 2026-12-13 (later): sear raw band committed (SEAR_RAW_BAND, 512f171; slope guard f632072): identical BEDs 8/8, time 279 s vs bits 272 s (2 of 3 rounds). Bits-raw deviation max 0.52 bit (windows <300 bp), therioserver /home/toki/tmp/sear_devchk. Fresh agent rechecks: overlap rule confirmed; band logic correct; ls fit correct but less robust to 1 % contamination (+7.3 vs +4.8); identity column = M/(M+X) in server ssearch36 (toy /home/toki/tmp/sear_idtoy) but M/(M+X+G) in source 36.3.8j1 (version dependence). Docs SINEderella bb7b891; Kimi handoff knowlege 4301304.
- 2026-12-13: ChatGPT review of update 3 checked: E censoring refuted (E 1e-6 at 50.5-51.7 bits < cuts 53.3-68.4, 0 hits lost; calibration has no -E); hit cap handled by SEAR_MAX_SEQS; chromosome 0.86 % N, 0 lowercase. knowlege REVIEW_CHATGPT_UPDATE_3.md
- 2026-12-13: N test: ssearch36 scores N -1, sear raw() fixed (8bd45d1, test_sear_raw_n.sh); N runs <=100 bridged as gaps, 500 splits; 0 main loci overlap N runs; scattered Ns in shuffle do not shift the cut (5 seeds). New default cut committed db6f0f2 (control 8/8, 99.74 % loci kept, +10 s/query).
- 2026-12-13: gap-identity test: counting gaps removes 17,056 of 76,079 merged loci (22 %), e1 queries lose 51-74 %; control 8/8. ssearch36 version that counts gaps would do this silently. Owner decision pending; false-locus control not run.
- 2026-12-13: reversed-chromosome control: 224 merged chance loci with current rule (0.3 % of 76,079), 4 with gaps counted; lost loci ~99 % non-chance -> recommend keeping gap-free identity, make sear build-independent. /home/toki/tmp/sear_revctl
- 2026-12-13: thread determinism: 1/4/8/16/32 threads give 0 of 24 differing files vs 16 threads on NC_080169.1, cuts identical (SINEderella b2fe83c). /home/toki/tmp/sear_threads
- 2026-12-13: sear computes its own identity (SEAR_IDENTITY=own default, SINEderella 24c3647): 0 differences vs ssearch36 on 247,242 hits, chromosome output identical (bits+raw), +14 % time (409 vs 358 s, one run). tests/test_sear_identity.sh
- 2026-12-13: own-identity slowdown located: ssearch36 -m 8CB costs ~0 extra (10.7 vs 10.8 s); gawk ident() 2.8 s per part (mawk 0.6 s) = ~56 s per chromosome. SINEderella WINDOW_SIZE.md
- 2026-12-13: faster sear identity function (SINEderella 6eed369): identical output (0/24 files, 2 runs), chromosome 399/400 -> 367/368 s; gawk part 1 2.74 -> 0.88 s.
- 2026-12-13: second Claude (sear-speed-handoff) claims F1-F6 rerun on therioserver, all agree: control 76,079 exact; fastsear 207 s vs sear 273 s (16 threads), 99.99 % of loci; sear -E 1e-6 drops secondary alignments above the cut (F4, whole-chromosome effect unmeasured).
- 2026-12-13: F4 follow-up: sear with -E "1e-6 1e-6" vs -E 1e-6 on the whole chromosome: 0 of 24 files differ (76,006 loci both). SINEderella WINDOW_SIZE.md
- 2026-12-13: sear default -E "1e-6 1e-6" (owner: change if plausible): 3 Mb piece old default lost 27/8/30 loci (e1-1/e1-2/e1-3), new = "10 10"; whole chromosome unchanged; tests PASS.
- 2026-12-13: second session F7/F8 rerun: fastsear final 134 s vs sear 273 s (16 thr), 76,072/76,079 loci; main sear with -E "1e-6 1e-6" adds 6 merged loci on the chromosome (e2-1, e2-4), all found by fastsear; -E change unchanged only with branch cut.

- 2026-12-14: second session (Q-F1) caught an addition error in my M3 gap count: 208,875 gapped hits of 247,242, not 220,875. Corrected in SINEderella docs/WINDOW_SIZE.md (6f8568b) and handoff main_session (b31973f). Identity result unchanged.

- 2026-12-14: message from the squamate/repeat-masking session (LINE_walker review): sear -s N means "stop after the part where hits reach N" in the ssearch36 path (sear 685-690 at 6f8568b, all hits of searched parts, part order) but "best N by score" in the minimap2 path (365-371). Confirmed in code. LINE_walker/SINE_walker call sear -s 200 and then pick by bitscore. Fix (one meaning, best N after all parts) is a result change: asked the owner. Already item 7 of knowlege projects/sear-audit-2026-10.md.
- 2026-12-14: owner said yes; sear -s fixed in SINEderella e20f491 (branch sear-window-size): -s N = best N loci by bit score in both modes, old early stop = --first N. Test on 3 Mb: no -s identical; -s 100 = best 100 of the unlimited run; --first 100 = old -s 100. Repeat-masking session told.
- 2026-12-14: agent test, merging short scaffolds before sear: does not pay. Galemys GCA_019455555.1: 10,432 of 12,306 scaffolds < 3 kb hold 0.48 % of bases, 1.2 % of windows; merged subset 1.8x slower; whole genome: cut shifts 0.4-2.2 bits, 121 of ~2.0 M loci lost. Report knowlege methods/exact-repeat-masking/sine_prefilter/agent_report_sear_merge_scaffolds.md.
- 2026-12-14: owner "merge": SINEderella sear-window-size merged into main (001c184), tree identical to the tested branch.
- 2026-12-15: ssearch36 time in sear = scalar sw_walign pass (89-91 %, perf); agent SIMD patch (knowlege sine_prefilter/ssearch36_sw_fwd_simd.diff): sear on chromosome 344 -> 156 s, identical; my independent rebuild: identical sear output on NW_026647136.1 and 400 Galemys scaffolds (1.45-1.5x on these small inputs). fastsear vs merged sear at 16 threads: 132 vs 368 s, 7/3 loci differ of ~76,000. Adoption of the patched binary: owner decision.

## 2026-12-15 patched ssearch36 adopted in SINEderella (owner "yes")
SINEderella main f73c3dc: tools/fasta36_simd (patch, build.sh with identity self-check, README); sear uses SEAR_SSEARCH, else the
built binary, else ssearch36 on PATH. Test therioserver /home/toki/tmp/simd_adopt: NW_026647136.1, 8 queries, 19 s vs 28 s, 0 of 24
files differ; fallback identical; 4 sear tests PASS. Doc: SINEderella docs/WINDOW_SIZE.md "Faster ssearch36".

## 2026-12-15 sear recall test (SINEderella 16c9246)
tests/test_sear_recall.sh + tests/data/sear_recall_expected.tsv: planted-copy genome, 516 copies; table must not change.
Deterministic, same with patched and conda ssearch36; fails on identity 70. Does not reach the cut region (copies >= 137 bits,
cut ~50), so the old -E setting gives the same table. Item 2 (split-independent cut) judged mostly done by spread sampling (db6f0f2).

## 2026-12-15 installed copies of sear; thorough fastsear test started (owner: "go. for faster option it needs more thorough testing")
Inventory, read-only (therioserver /home/toki maxdepth any except tmp; Monsoon /home and /scratch maxdepth 3; KIT /data/V/toki, /data/W/toki, /home/toki maxdepth 3):
no server copy has the new -s (best N). therioserver: about 42 dated SINEderella folders, none on PATH. Monsoon PATH: /home/sk4386/bin/SINEderella-dev/sear
(2026-02-23). KIT PATH: /data/V/toki/bin/sear -> /data/V/toki/repos/sear2k/sear (separate GitHub repo sear2k, clone 2026-10-13); /data/V/toki/bin/SINEderella ->
/data/V/toki/repos/SINEderella (sear of 2026-11-18). LINE_walker and SINE_walker call `sear -s N -k` from PATH. Nothing replaced: owner decides.
Test: therioserver /home/toki/tmp/fs_thorough (all.sh, all.log); limits written in the session brief before the run.

## 2026-12-15 new sear installed on KIT and DRAGEN (owner: "yes, monsoon is unavailable due to vpn but scan dragen and replace too")
SINEderella e450a22 on both, patched ssearch36 built there, recall test PASS, `-s 100` = best 100. Paths and backups: SINEderella docs/WINDOW_SIZE.md, last section.
DRAGEN's conda ssearch36 36.3.8e gives bit score inf with -z 3 (sear: 0 loci, silent); sear now stops with an error. Monsoon pending (VPN).

## 2026-12-15 thorough fastsear test finished: not adopted
Whole hedgehog genome 1,692 s sear vs 1,029 s fastsear; 3,562 of 5,238,860 loci missed (limit 0.01 %, got 0.068 %). Table and causes: SINEderella docs/WINDOW_SIZE.md, last section.

### 2026-12-15 — side-by-side copies: when does `sear` report two as one locus?
Hedgehog chromosome NC_080169.1, 8 queries, `sear` e450a22 unchanged; work folder therioserver:/home/toki/tmp/sbs/. Method and counts:
SINEderella docs/WINDOW_SIZE.md, section "Two side-by-side copies reported as one locus". 448 of 221,807 loci hold two copies; in 149
both would be reported alone. Flank gate: 150 bp outside the pair, both sides, no other match in the genome (blastn, word 11, E 1e-3):
20 of the 416 joined loci tested passed; for e2-3longA 7 of 82 joined, 5 of 82 joined with one partial copy, 40 of 391 kept apart.
Alignment (query on top; 7 + 5 + 12 pairs, 50-bp flanks lower case, packed): eri/alignments/eeu_NC080169_e2-3longA_side_by_side.aln.fa
- In all 7 joined pairs the second copy follows the last base of the first copy's A-rich tail with no other sequence between. The cut
  point in the first copy differs from pair to pair, so these look like separate insertions into an older tail, not one fixed dimer.
