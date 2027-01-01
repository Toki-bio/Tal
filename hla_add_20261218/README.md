# hla_add_20261218

*Hipposideros larvatus* (hla) on current SINEderella main (6d4798f), with `consensus_386seqs` rebuilt by the chunk method
(121 SubFam chunks without the 11-bp CTCTGAGCAGC insertion; 448 nt, was 438). The other 30 consensuses are those of
`bank31_hla` (`../hla_hlabank_20261030/`). Old against rebuilt consensus: `../hla_hlabank_20261030/consensus_comparisons.html`.

How it was made: the 2026-12-17 run (`../hla_hlabank_20261030/`, SINEderella bf2480a) was taken as the source.
`SINEderella --exclude consensus_386seqs` removed the old form, and `SINEderella --add new386.fa --families families33_hla.tsv`
added the rebuilt one. Only copies that the new consensus hits are voted again; all other copies keep their assignment.
Then flank scan stages 1-7, publish (`publish_run.sh`) and pack (`../rhin/final_readme_extras/pack_final.sh`).

- Server: therioserver `/home/toki/rhin/rerun_main_20261218/addrun/run_add_20261218_121526` (made from `run_excl_20261218_114648`);
  code `/home/toki/SINEderella_main_20261218` (main 6d4798f); post-run chain `/home/toki/rhin/rerun_main_20261218/hla_add_20261218/post.sh`.
- Post-run chain: 2026-12-18 13:34 to 15:40 (server time). Commands and tool versions: `manifest.txt`; stage times: `pipeline_stages.txt`.
- Tables below: `make_readme_tables.py` (run from the Tal root), reading this folder and `../hla_hlabank_20261030/`.

## Verdicts (every copy; `loci_verdict.tsv.gz`, rules SINEderella `docs/VERDICTS.md`)

| | copies |
|---|---|
| copies in the list | 260,292 |
| assigned to a subfamily | 250,766 |
| SINE loci | 189,131 |
| grey zone | 56,085 |
| not SINE | 15,076 |

**Per family, assigned copies (source: hla_add_20261218/loci_verdict.tsv.gz, families.tsv)**

| family | subfamilies with copies | assigned | SINE | grey | not SINE |
|---|---|---|---|---|---|
| MEG | 3 | 510 | 42 | 31 | 437 |
| Rhin | 22 | 250,256 | 189,089 | 56,054 | 5,113 |

**Verdict reasons, this run against hla_hlabank_20261030 (sources: both loci_verdict files)**

| verdict and reason | hla_hlabank_20261030 | this run |
|---|---|---|
| SINE | 191,687 | 189,131 |
| grey: flanks masked (repeat) or untestable | 28,824 | 56,085 |
| grey: subfamily flank uniqueness could not be tested | 11 | 0 |
| not SINE: flanks shared with another copy | 7,848 | 5,042 |
| not SINE: not assigned to a subfamily | 13,715 | 9,526 |
| not SINE: same flank at the same place in many copies | 19,267 | 101 |
| not_SINE: subfamily flanks still shared at the expansion limit (not interspersed) | 418 | 407 |

**Copies in both runs whose verdict reason changed (top 10)**

| hla_hlabank_20261030 | this run | copies |
|---|---|---|
| not SINE: same flank at the same place in many copies | grey: flanks masked (repeat) or untestable | 16,171 |
| SINE | grey: flanks masked (repeat) or untestable | 7,231 |
| not SINE: flanks shared with another copy | grey: flanks masked (repeat) or untestable | 2,752 |
| not SINE: not assigned to a subfamily | SINE | 2,656 |
| not SINE: same flank at the same place in many copies | SINE | 2,577 |
| not SINE: not assigned to a subfamily | grey: flanks masked (repeat) or untestable | 792 |
| SINE | not SINE: not assigned to a subfamily | 670 |
| not SINE: flanks shared with another copy | SINE | 198 |
| not SINE: not assigned to a subfamily | not SINE: flanks shared with another copy | 187 |
| grey: flanks masked (repeat) or untestable | not SINE: not assigned to a subfamily | 140 |

Copies in both lists: 255,828; only in hla_hlabank_20261030: 5,942; only in this run: 4,464.

**Firm copies per subfamily, changes of 100 or more or to 0 (source: both summary.by_subfam.tsv)**

| subfamily | hla_hlabank_20261030 | this run | change |
|---|---|---|---|
| consensus_28seqs | 11,503 | 16,331 | +4,828 |
| consensus_47seqs | 41,267 | 37,725 | -3,542 |
| consensus_386seqs_ins | 52,839 | 54,168 | +1,329 |
| consensus_386seqs | 91,573 | 90,746 | -827 |
| consensus_10seqs_noterm | 4,500 | 4,994 | +494 |
| r5_27seqs_hla | 858 | 1,227 | +369 |
| consensus_29seqs | 10,713 | 10,945 | +232 |
| r9_15seqs | 813 | 622 | -191 |
| r9_ext | 4,205 | 4,370 | +165 |
| r8_hla | 11,029 | 10,871 | -158 |
| r5_r5_P48_hla | 533 | 661 | +128 |
| r5_r5_P48_hla007 | 562 | 437 | -125 |
| r5_r6_long_hla | 3,273 | 3,380 | +107 |
| MEG-T2 | 84 | 0 | -84 |
| r1_r3_P2 | 18 | 0 | -18 |
| r3_58seqs | 15 | 0 | -15 |
| r2_3seqs | 13 | 0 | -13 |
| r1_r3_P1 | 6 | 0 | -6 |
| r4_32seqs | 5 | 0 | -5 |

## Why the verdicts differ from the 2026-12-17 run

Most of the difference comes from the flank test (stage 9), not from the new consensus. In the 2026-12-17 run (bf2480a)
the 5' flanks were never repeat-masked, because of a strand-orientation bug that main fixed on 2026-11-01. The rule
"same flank sequence at the same place in 10 or more copies = not SINE" therefore saw sequence that main now masks as
repeat. In this run those copies are grey ("flanks masked") instead: 16,171 copies.

2,577 copies that the old run called "same place" are now SINE. A check (2026-12-18) showed that copies in such groups
mostly sit right next to another repeat: the end of an upstream element on the 5' side, or the head of a following SINE
on the 3' side. They were not copies duplicated together with their neighbourhood. A version of stage 9 that rebuilt
these groups from the unmasked flanks was tested and dropped, because it would call SINEs next to other SINEs "not SINE"
(owner's decision 2026-12-18: publish with main's verdicts). Notes: `C:\work\Raks_COI\results\hla_split386\README.md`.

Six small subfamilies have no firm copies in this run (MEG-T2, r1_r3_P1, r1_r3_P2, r2_3seqs, r3_58seqs, r4_32seqs), and r10_19seqs fell from 28 to 8.
Of their 141 firm copies in the old run, 109 are `rejected_low_bitscore` here and 32 are not in this run's list. Not traced yet.

## Consensus rebuild check (`consensus_audit/summary.tsv`)

`consensus_386seqs` rebuilt from its copies: 447 bp against 448 in the bank, 2 mismatches. MEG-RL, MEG-RS, MEG-TR and
r10_r8_P18del: DIVERGED (unchanged consensuses).

## Contents

| Path | What |
|---|---|
| `report.html` | full report |
| `loci_verdict.tsv.gz`, `flank_verdict.tsv` | per-copy and per-subfamily verdicts |
| `alignments/` | plates (SINE loci, topped up with grey copies marked [grey]) |
| `family_view/` | family roll-up per copy, partial copies |
| `continuation/`, `flankscan/`, `end_extension/` | continuation check; flank scan stages 1-7; step 1 end extension |
| `assignment_stats.tsv`, `summary.by_subfam.tsv` | per-consensus numbers |
| `flank_twins.tsv`, `array_flag.tsv`, `satellites/` | flank twins, tandem-array share, satellite screen |
| `length_variants/`, `consensus_audit/` | length-version test; each consensus rebuilt from its copies |
| `composite_units.tsv`, `consensus_blocks.tsv`, `families.tsv` | composites read as units; the bank as blocks; family of each consensus |
| `consensuses.clean.fa`, `manifest.txt`, `pipeline_stages.txt` | the bank; tool versions and command; stage times |

Name: `r6_hla` was called `r5_r6_short_hla` until 2027-01-01 (it is a single r6 unit). Renamed in this folder, file names included;
the run on the server keeps the old name.

Name: `r5_r3_hla020` was called `r1_r3_P1_hla020` until 2027-01-01 (its first unit is of r5 type, not r1). Renamed in this folder, file names included; the run on the server keeps the old name.
