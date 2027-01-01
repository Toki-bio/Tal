# hla_hlabank_20261030

*Hipposideros larvatus* (hla), bank `bank31_hla` (31 consensuses). It is `bank30_hla` with two changes:

- `consensus_386seqs` is split in two: `consensus_386seqs` without the 11-bp CTCTGAGCAGC and `consensus_386seqs_ins` with it (`split386/`).
- `r5_r3_P34`, `r5_r5_P48` and `r5_27seqs`, carried over from the *Rhinolophus sinicus* bank, had 3' ends and indels unlike the hla copies. Each is replaced by a consensus rebuilt from the hla SINE copies: `r5_r3_P34_hla` (381 bp), `r5_r5_P48_hla` (330 bp), `r5_27seqs_hla` (183 bp).

Build of `bank30_hla`: `../hla_rsibank_20261026/peel/README.md`. SINEderella branch `end-extension` bf2480a (main a9d2a51 + the step 1 end extension, `docs/END_EXTENSION.md`; not merged into main); flank scan stages 1-7 and the report rebuild.

- Server: therioserver `/home/toki/rhin/rerun31_20261217/` (`bank31_hla.fa`, `families31_hla.tsv`, `launch_hla31.sh`; run folder `hla_hlabank_20261030/run_20261217_191254`); publish set packed with `../hla_bank_20261030/pack_final.sh`.
- Run: start 2026-12-17 19:12:54; done 2026-12-18 00:49:25 (server time).
- The length-version test failed inside the run because `ssearch36` cannot open a file path this long; it was rerun through a short symlink and the report rebuilt.

## Verdicts (every copy; `loci_verdict.tsv.gz`, rules SINEderella `docs/VERDICTS.md`)

| | copies |
|---|---|
| copies in the list | 261,770 |
| assigned to a subfamily | 248,055 |
| SINE loci (all copies) | 191,687 |
| grey zone (all copies) | 28,835 |
| not SINE (all copies) | 41,248 |

Copies without a subfamily are listed as not SINE in this table, partial copies included (below).

Per family (copies assigned to a subfamily):

| family | subfamilies with copies | assigned | SINE | grey | not SINE |
|---|---|---|---|---|---|
| MEG | 4 | 560 | 122 | 9 | 429 |
| Rhin | 27 | 247,495 | 191,565 | 28,826 | 27,104 |

## Family roll-up and partial copies (`family_view/`)

| family | copies | subfamily-firm | near tie | family only | not firm |
|---|---|---|---|---|---|
| MEG | 637 | 560 | 22 | 77 | 0 |
| Rhin | 261,133 | 247,495 | 4,692 | 13,596 | 42 |

Partial copies (family-firm, covering < 60 % of every competing consensus): 7,893, plus 142 below their stretch bar; 224 stretches (`partial_stretches.tsv`, `partial_copies.tsv`). Largest stretches:

| stretch | copies | median length | spans |
|---|---|---|---|
| Rhin_partial1 | 1,278 | 155 | consensus_386seqs_ins:304-464,consensus_386seqs:285-438 |
| Rhin_partial2 | 1,023 | 99 | consensus_386seqs:1-99 |
| Rhin_partial3 | 730 | 111 | consensus_386seqs_ins:349-464,consensus_386seqs:330-438 |
| Rhin_partial4 | 431 | 191 | consensus_386seqs:248-438 |
| Rhin_partial5 | 409 | 168 | consensus_386seqs:1-168 |
| Rhin_partial6 | 396 | 70 | r5_r5_P48_hla007:251-323 |
| Rhin_partial7 | 245 | 153 | consensus_10seqs_noterm:1-153,consensus_12seqs:1-153 |
| Rhin_partial8 | 212 | 188 | consensus_386seqs_ins:1-189 |

## Against hla_rsibank_20261026 (same genome, rsi bank21_nor1)

Measured on the earlier run of this folder with `bank30_hla` (2026-10-30), not repeated with `bank31_hla`.

| | hla_rsibank_20261026 | hla_hlabank_20261030 |
|---|---|---|
| copies in the list | 233,325 | 261,557 |
| assigned to a subfamily | 191,014 (81.9 %) | 247,503 (94.6 %) |
| SINE loci | 144,006 | 188,923 |
| grey zone | 21,012 | 28,608 |
| not SINE | 68,307 | 44,026 |
| largest group: mean similarity to its consensus | r10_r8_P18 0.365 | consensus_386seqs 0.876 |

Copies matched between the runs by >= 50 % reciprocal overlap on the same strand (`compare_to_hla_rsibank/`); 229,812 matched, 31,765 only in the new run, 5,743 only in the old run. Where the copies went (largest flows):

| old consensus | copies | new consensus (copies) |
|---|---|---|
| r10_r8_P18 | 140,029 | consensus_386seqs 138,267 |
| unassigned | 42,311 | consensus_47seqs 18,764; consensus_28seqs 7,983; still unassigned 5,608 |
| (not in the old list) | 31,765 | consensus_47seqs 22,931; unassigned 4,429; consensus_28seqs 3,473 |
| r5_r6_P26 | 14,868 | consensus_29seqs 9,542; r5_r6_long_hla 3,107; r5_r3_hla020 515 |
| r8_83seqs | 11,625 | r8_hla 10,986 |
| r1_r2_r3_r3_C11 | 9,727 | consensus_10seqs_noterm 3,508; consensus_10seqs_b 2,665; consensus_12seqs 2,620 |
| r9_15seqs | 5,130 | r9_ext 4,178; r9_15seqs 796 |
| r6_210seqs | 2,938 | r6_hla 2,060; r5_r6_long_hla 511 |
| r1_r3_P1 | 1,834 | consensus_12seqs 936; r5_r3_hla020 652 |
| r10_r8_P18del | 1,423 | unassigned 895; consensus_386seqs 390; r10_r8_P18del 115 |

rsi consensuses kept in the bank that now collect few firm copies: r1_r2_r3_r3_C11 14, r1_r3_P1 8, r7_133seqs 67, r10_19seqs 36, r5_27seqs 185, r10_r8_P18del 144.

## Step 1 end extension in this run (`end_extension/`)

2,246 loci moved (1,773 extended at the 5' end, 482 at the 3' end, some at both; `loci_extended.tsv`). Groups with 3 or more moved loci:

| group | side | windows | extended | median bp | flag |
|---|---|---|---|---|---|
| consensus_10seqs_noterm | 5' | 7,744 | 1,275 | 52 | |
| r10_19seqs | 3' | 1,635 | 451 | 48 | >= 20 % of the group grew |
| r5_r5_P48_hla007 | 5' | 2,741 | 443 | 42 | |
| r10_19seqs | 5' | 1,660 | 37 | 79 | |
| MEG-RS | 3' / 5' | 514 | 24 / 18 | 60 / 36 | |
| r10_r8_P18del | 3' | 583 | 7 | 86 | |

## Shorties are complete short elements (`shortie_check/`)

Measured on the `bank30_hla` run (2026-10-30).

consensus_47seqs (128 bp) and consensus_28seqs (134 bp) are the head of the long elements (consensus_10seqs_b, consensus_29seqs, consensus_12seqs: first ~150 bp at 96-99 %, with an ~18 bp deletion in the shorties). Their genome copies stop where the consensus stops:

| test | result |
|---|---|
| shared 10-mers past either end, all copies (step 1 end extension) | 0 (42,402 windows for 47seqs, 11,191 for 28seqs) |
| 150 bp 3' flank of 100 random SINE copies each, ssearch36 against the long-element bodies (consensus position 150 to end), E < 1e-3 | 47seqs 2 of 100; 28seqs 0 of 100 |
| control: 150 bp after the head in 100 random SINE copies each of consensus_10seqs_b and consensus_29seqs, same search | 99 of 100; 100 of 100 |
| verdicts of assigned copies | 47seqs SINE 30,934, grey 6,661, not SINE 4,141; 28seqs SINE 8,998, grey 1,880, not SINE 626 |

Plate: `shortie_check/hla_shorties_flank150.aln.fa`: the 5 consensuses and 100 random SINE copies of each shortie with 150 bp genome flanks (copy upper case, flanks lower case, element orientation), mafft localpair; script `shortie_plate.sh`.

## Consensus differences, bank30_hla (2026-10-30) to bank31_hla (2026-12-17)

27 of the 30 consensuses are identical in sequence (all names kept, including consensus_386seqs, 438 nt). Four consensuses are new, three old ones dropped (old and new aligned with mafft, `therioserver:/home/toki/rhin/rerun31_20261217/cmp/`):

| old (bank30) | new (bank31) | length | change |
|---|---|---|---|
| consensus_386seqs | consensus_386seqs (kept) | 438 | unchanged: the form without CTCTGAGCAGC |
| consensus_386seqs | consensus_386seqs_ins | 466 | new: the form with the 11-nt CTCTGAGCAGC at old position 48; a second insertion of 9-11 nt (CCGTGAGCT / CCATGAGCCGC) near old position 230-241; 9 A at the 3' end; 32 substitutions against the old 438 (401 identical; 35 / 398 with another gap penalty, the count depends on where the gaps are placed). Alignments with the differences marked: `consensus_comparisons.html` |
| r5_r3_P34 | r5_r3_P34_hla | 370 to 381 | rebuilt from hla copies: 12 nt TTCCCCTTCCCC (old 348) absent in the new one; four insertions of 10, 3, 5 and 6 nt; 40 substitutions (317 identical) |
| r5_r5_P48 | r5_r5_P48_hla | 308 to 330 | rebuilt from hla copies: insertions of 9 nt (old 120), 4 nt (old 249) and 8 A at the 3' end; 27 substitutions (280 identical) |
| r5_27seqs | r5_27seqs_hla | 178 to 183 | rebuilt from hla copies: 5-nt insertion AACTT (old 115); 11 substitutions (165 identical) |

Firm copies, old to new: consensus_386seqs 143,098 to 91,573 (+ consensus_386seqs_ins 52,839); r5_r3_P34 510 to r5_r3_P34_hla 1,648; r5_27seqs 185 to 858; r8_hla 12,107 to 11,029; r5_r6_long_hla 3,779 to 3,273; r6_hla 2,848 to 2,496. Code of the run: SINEderella branch end-extension bf2480a (an ancestor of main; main is 201 commits ahead of it on 2026-12-18).

## Heads against tRNA genes (`trna_plates/`)

Plates made for the 31 consensuses of `bank31_hla` (run_20261217_191254), by the workflow's own tRNA step run on the new bank (no Rfam / tRNAscan-SE columns). One plate per consensus: the consensus against its best-scoring human tRNA gene (GtRNAdb hg19, 419 genes), aligned by the same ssearch36 that scored it (SINEderella `tools/trna_heads.sh` + `tools/trna_plates.py`). Aligned part in upper case, the rest in lower case. "Shuffles" = best score of 20 dinucleotide shuffles of the consensus. Scores vary by a few bits between runs of the same search. Page with ViewAlign links: https://toki-bio.github.io/Tal/hla_hlabank_20261030/trna_plates/index.html

| consensus | best tRNA gene | identity | aligned | consensus span | bits | shuffles max | next amino acid (bits) | call |
|---|---|---|---|---|---|---|---|---|
| MEG-RL | tRNA-Arg-TCT-1-1 | 62.5 % | 40 nt | 86-125 | 20.3 | 26.0 | none listed | below shuffles |
| MEG-RS | tRNA-Arg-TCT-1-1 (tied: tRNA-Thr-AGT-2-1, 18.9 bits) | 62.5 % | 40 nt | 86-125 | 20.3 | 24.5 | Thr-AGT 18.9 (1.4 lower) | below shuffles |
| MEG-T2 | tRNA-Val-TAC-1-1 | 94.5 % | 74 nt | 6-79 | 77.9 | 26.9 | Met-CAT 40.0 (37.9 lower) | head |
| MEG-TR | tRNA-Val-TAC-1-1 | 94.5 % | 55 nt | 1-55 | 66.1 | 23.4 | Ala-AGC 37.7 (28.4 lower) | head |
| consensus_10seqs_b | tRNA-Ile-GAT-1-2 | 76.1 % | 71 nt | 255-321 | 39.1 | 26.2 | Lys-CTT 33.2 (5.9 lower) | head |
| consensus_10seqs_noterm | tRNA-Ile-GAT-1-2 (tied: tRNA-Lys-CTT-4-1, 40.4 bits) | 77.6 % | 69 nt | 255-321 | 41.7 | 26.2 | Lys-CTT 40.4 (1.3 lower) | head |
| consensus_12seqs | tRNA-Ile-GAT-1-2 | 78.3 % | 71 nt | 239-307 | 44.5 | 26.0 | Lys-CTT 40.0 (4.5 lower) | head |
| consensus_28seqs | tRNA-Ile-GAT-1-2 | 78.6 % | 82 nt | 6-87 | 35.8 | 24.7 | Tyr-GTA 29.6 (6.2 lower) | head |
| consensus_29seqs | tRNA-Ile-GAT-1-2 | 78.6 % | 71 nt | 124-193 | 49.6 | 23.5 | Lys-CTT 38.0 (11.6 lower) | head |
| consensus_386seqs | tRNA-Pro-AGG-1-1 (tied: tRNA-Ala-AGC-4-1, 31.5 bits) | 77.8 % | 62 nt | 14-67 | 32.2 | 26.1 | Ala-AGC 31.5 (0.7 lower) | head |
| consensus_386seqs_ins | tRNA-Pro-CGG-2-1 (tied: tRNA-Leu-CAA-3-1, 27.0 bits) | 67.7 % | 73 nt | 14-85 | 27.3 | 30.4 | Leu-CAA 27.0 (0.3 lower) | below shuffles |
| consensus_47seqs | tRNA-Lys-TTT-5-1 (tied: tRNA-Ser-GCT-5-1, 28.7 bits) | 72.2 % | 79 nt | 6-84 | 28.9 | 27.6 | Ser-GCT 28.7 (0.2 lower) | head |
| r10_19seqs | tRNA-Ile-AAT-5-3 | 79.7 % | 74 nt | 1-74 | 63.8 | 25.8 | Thr-CGT 43.9 (19.9 lower) | head |
| r10_r8_P18del | tRNA-Ile-AAT-5-3 | 79.7 % | 74 nt | 6-79 | 59.7 | 28.7 | Thr-CGT 41.3 (18.4 lower) | head |
| r1_r2_r3_r3_C11 | tRNA-Ile-AAT-8-1 | 75.7 % | 75 nt | 6-80 | 48.6 | 27.3 | Lys-CTT 35.8 (12.8 lower) | head |
| r1_r3_P1 | tRNA-Ile-AAT-8-1 | 74.3 % | 75 nt | 6-80 | 46.3 | 26.3 | Thr-CGT 35.2 (11.1 lower) | head |
| r5_r3_hla020 | tRNA-Ile-AAT-5-3 | 76.7 % | 75 nt | 6-79 | 46.3 | 27.3 | Lys-CTT 38.8 (7.5 lower) | head |
| r1_r3_P2 | tRNA-Ile-AAT-8-1 | 74.3 % | 75 nt | 6-80 | 48.0 | 26.6 | Lys-CTT 34.5 (13.5 lower) | head |
| r2_3seqs | tRNA-Ile-AAT-2-1 | 74.2 % | 67 nt | 1-66 | 42.7 | 24.7 | Asn-GTT 31.8 (10.9 lower) | head |
| r3_58seqs | tRNA-Ile-AAT-5-3 | 74.6 % | 68 nt | 1-67 | 44.8 | 24.8 | Thr-CGT 37.1 (7.7 lower) | head |
| r4_32seqs | tRNA-Ile-AAT-2-1 | 75.8 % | 67 nt | 1-66 | 45.9 | 26.5 | Asn-GTT 34.2 (11.7 lower) | head |
| r5_27seqs_hla | tRNA-Ile-AAT-5-3 | 78.1 % | 74 nt | 6-78 | 55.3 | 24.0 | Lys-CTT 44.2 (11.1 lower) | head |
| r5_r3_P34_hla | tRNA-Ile-GAT-1-2 | 82.9 % | 71 nt | 151-220 | 56.2 | 27.0 | Thr-CGT 40.0 (16.2 lower) | head |
| r5_r5_P48_hla | tRNA-Ile-AAT-5-3 | 80.8 % | 74 nt | 6-78 | 57.1 | 27.1 | Thr-CGT 40.9 (16.2 lower) | head |
| r5_r5_P48_hla007 | tRNA-Ile-GAT-1-2 | 78.6 % | 71 nt | 124-193 | 52.1 | 28.5 | Lys-CTT 39.8 (12.3 lower) | head |
| r5_r6_long_hla | tRNA-Ile-GAT-1-2 | 81.2 % | 71 nt | 122-190 | 53.7 | 26.3 | Lys-CTT 36.5 (17.2 lower) | head |
| r6_hla | tRNA-Ile-AAT-5-3 | 81.4 % | 71 nt | 6-75 | 55.7 | 24.5 | Lys-CTT 40.0 (15.7 lower) | head |
| r7_133seqs | tRNA-Ile-AAT-5-3 | 86.5 % | 74 nt | 5-78 | 76.5 | 30.5 | Lys-CTT 50.8 (25.7 lower) | head |
| r8_hla | tRNA-Ile-AAT-5-3 | 87.8 % | 74 nt | 6-79 | 81.5 | 24.7 | Lys-CTT 49.9 (31.6 lower) | head |
| r9_15seqs | tRNA-Ile-AAT-5-3 | 93.2 % | 74 nt | 5-78 | 92.2 | 24.5 | Lys-CTT 50.3 (41.9 lower) | head |
| r9_ext | tRNA-Ile-AAT-5-3 | 90.5 % | 74 nt | 6-79 | 87.6 | 27.7 | Lys-CTT 50.6 (37.0 lower) | head |

**consensus_386seqs_ins** has no tRNA-like head by this test: its best hit (tRNA-Pro-CGG-2-1, 27.3 bits) is below the shuffles (30.4), while consensus_386seqs has Pro 32.2 bits above its shuffles (26.1). MEG-RL and MEG-RS are 5S-derived (Rfam 5S_rRNA 1-119; checked in the bank30 run), so their best tRNA hit is below the shuffles.

### First monomer of consensuses 10, 12 and 28 (`trna_plates/first_monomer/`)

The 12-nt insertion at positions 32-43 of the first monomer (a tandem duplication of the AAGAG stretch: TTAGCTTAAGAG, TTGGCTTAAGAG, CTTGCTCAAGAG, CTCGCTCAAGAG) was tested by aligning monomer 1 (positions 1-89) with and without it against all 419 tRNA genes. Best hit is a tRNA-Ile gene in all eight cases, all above the best shuffle (30.7 bits of 50 shuffles). Bits with insertion / without: 10seqs_b 40.5 / 51.1; 10seqs_noterm 32.9 / 46.3; 12seqs 36.3 / 45.5; 28seqs 38.4 / 46.7. So the insertion lowers the score by 9-13 bits (a gap against the gene) and leaves the isotype unchanged. Alignments: `trna_plates/first_monomer/alignments_vs_tRNA-Ile-GAT-1-2.txt`.


## Contents
| Path | What |
|---|---|
| `report.html` | full report |
| `loci_verdict.tsv.gz`, `flank_verdict.tsv` | per-copy and per-subfamily verdicts |
| `family_view/` | family roll-up per copy, partial copies, stretches, the composite stretches searched in step 1 |
| `alignments/` | plates (SINE loci, topped up with grey copies marked [grey]) |
| `alignments/<sp>_all_copies_subfam30k.aln.fa` | step 1 SubFam: 600 chunk consensuses of 30,000 random copies of all subfamilies, aligned with the bank consensuses |
| `end_extension/` | step 1 end extension: per group and side (`ends_extension.tsv`), every moved locus (`loci_extended.tsv`) |
| `compare_to_hla_rsibank/` | per-copy cross-tab against hla_rsibank_20261026 (`crosstab.tsv`, `by_new.tsv`, `by_old.tsv`, `crosstab.sh`) |
| `continuation/`, `flankscan/` | continuation check; flank scan stages 1-7 |
| `assignment_stats.tsv`, `summary.by_subfam.tsv` | per-consensus numbers |
| `flank_twins.tsv`, `array_flag.tsv`, `satellites/` | flank twins, tandem-array share, satellite screen |
| `length_variants/`, `consensus_audit/` | length-version test; each consensus rebuilt from its copies |
| `composite_units.tsv`, `consensus_blocks.tsv` | composites read as units; the bank as blocks |
| `consensuses.clean.fa`, `manifest.txt`, `pipeline_stages.txt` | the bank; tool versions and command; stage times |
| `consensus_comparisons.html` | old against new consensus, aligned, substitutions and gaps highlighted (386 split, r5_r3_P34, r5_r5_P48, r5_27seqs); FASTAs in `consensus_comparisons/` |
| `consensuses.html` | all 31 consensuses: length, copies old to new, audit, tRNA head, what changed and why |
| `trna_plates/` | each consensus against its best tRNA gene (ViewAlign plates) + `index.tsv` |

## The two consensus_386seqs forms

Firm copies: `consensus_386seqs` 91,573, `consensus_386seqs_ins` 52,839. Length-version test: UNLINKED_ENDS (the two forms end at separate places, 413 and 462 bp, but the bases inside follow the length only weakly, linkage index 0.32). Alignments of the split: `split386/`; therioserver `/home/toki/rhin/hla_split386_20261216/`.

## Consensus rebuild check (`consensus_audit/summary.tsv`)

`SHORTER` (the rebuilt consensus is shorter than the bank one): `consensus_386seqs_ins` 465 / 440 bp, `r5_r5_P48_hla` 330 / 293, `r5_r5_P48_hla007` 323 / 284, each with 0 mismatches in the first rebuild, plus MEG-T2, r10_19seqs, r1_r2_r3_r3_C11. `DIVERGED`: MEG-RL, MEG-RS, r10_r8_P18del (unchanged consensuses, not yet corrected).

Name: `r6_hla` was called `r5_r6_short_hla` until 2027-01-01 (it is a single r6 unit). Renamed in this folder, file names included;
the run on the server keeps the old name.

Name: `r5_r3_hla020` was called `r1_r3_P1_hla020` until 2027-01-01 (its first unit is of r5 type, not r1). Renamed in this folder, file names included; the run on the server keeps the old name.
