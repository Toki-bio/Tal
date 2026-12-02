# rhi_final_20261202

*Rhinolophus hipposideros* (rhi), hap1 of the DToL assembly mRhiHip2 (`GCA_964194185.1`, mRhiHip2.hap1.1; mitogenome removed),
run identical to `rfe_final_20261115` and `rsi_final_20261102`: SINEderella main f2457a8, bank `bank21_nor1` (the *Rhinolophus
sinicus* bank, 21 consensuses), families as `rsi_families_nor1.tsv` (Rhin, MEG); regular search, composite-piece search, end
extension, unit/composite vote rule, 5' flank mask, border loop with the junction design. therioserver
`/home/toki/rhin/rhi_final_20261202/` (genome `/home/toki/rhin/genomes/rhi.fna`, launcher
`/home/toki/rhin/final_bank_20261026/launch_final_20261102.sh`, code `/home/toki/SINEderella_main_20261102`); flank scan stages
1-7 and the report rebuild as for rfe_final_20261115. The other haplotype is `rhi2_final_20261202`.

- Run: start 2026-12-02 12:00:00; done 2026-12-02 13:57:28.

## Verdicts (every copy; `loci_verdict.tsv.gz`, rules SINEderella `docs/VERDICTS.md`)

| | copies |
|---|---|
| copies in the list | 68,744 |
| assigned to a subfamily | 62,576 |
| SINE loci (all copies) | 49,877 |
| grey zone (all copies) | 11,997 |
| not SINE (all copies) | 6,870 |

Copies without a subfamily are listed as not SINE in this table, partial copies included (below).

Per family (copies assigned to a subfamily):

| family | subfamilies with copies | assigned | SINE | grey | not SINE |
|---|---|---|---|---|---|
| MEG | 4 | 518 | 69 | 449 | 0 |
| Rhin | 17 | 62,058 | 49,808 | 11,548 | 702 |

## Family roll-up and partial copies (`family_view/`)

| family | copies | subfamily-firm | near tie | family only | not firm |
|---|---|---|---|---|---|
| MEG | 575 | 518 | 18 | 57 | 0 |
| Rhin | 68,169 | 62,058 | 4,017 | 6,106 | 5 |

Partial copies: 3,984 rows in `partial_copies.tsv`; 97 stretches (`partial_stretches.tsv`). Largest stretches:

| stretch | copies | median length | spans |
|---|---|---|---|
| Rhin_partial1 | 2,091 | 98 | r1_r3_P1:1-98, r1_r3_P2:1-98 |
| Rhin_partial2 | 358 | 105 | r10_r8_P18:293-426, r10_r8_P18del:147-253 |
| Rhin_partial3 | 156 | 115 | r1_r3_P1:315-429, r1_r3_P2:172-286 |
| Rhin_partial4 | 121 | 194 | r1_r3_P1:1-198, r1_r2_r3_r3_C11:1-192 |
| Rhin_partial5 | 83 | 130 | r1_r2_r3_r3_C11:1-136, r1_r3_P1:1-132, r1_r3_P2:1-115 |
| Rhin_partial6 | 79 | 271 | r1_r2_r3_r3_C11:335-607, r1_r3_P1:199-446 |
| Rhin_partial7 | 72 | 73 | r10_r8_P18del:1-77, r10_19seqs:1-72 |
| Rhin_partial8 | 67 | 70 | r1_r3_P1:1-70, r1_r3_P2:1-70 |

## Contents
| Path | What |
|---|---|
| `report.html` | full report |
| `flank_verdict.tsv` | per-subfamily verdicts (the per-copy `loci_verdict.tsv.gz` is on therioserver; `*.gz` is not committed here) |
| `family_view/` | family roll-up per copy, partial copies, stretches, the composite stretches searched in step 1 |
| `alignments/` | plates (SINE loci, topped up with grey copies marked [grey]) |
| `alignments/rhi_all_copies_subfam30k.aln.fa` | step 1 SubFam: 600 chunk consensuses of 30,000 random copies of all subfamilies, aligned with the bank consensuses |
| `end_extension/` | step 1 end extension: per group and side (`ends_extension.tsv`), every moved locus (`loci_extended.tsv`) |
| `trna_plates/` | each consensus against its best tRNA gene (SINEderella `tools/trna_plates.py`) |
| `continuation/`, `flankscan/` | continuation check; flank scan stages 1-7 |
| `assignment_stats.tsv`, `summary.by_subfam.tsv` | per-consensus numbers |
| `flank_twins.tsv`, `array_flag.tsv`, `satellites/` | flank twins, tandem-array share, satellite screen |
| `length_variants/`, `consensus_audit/` | length-version test; each consensus rebuilt from its copies |
| `composite_units.tsv`, `consensus_blocks.tsv`, `unit_rule_*.tsv` | composites read as units; the bank as blocks; unit/composite vote rule |
| `manifest.txt`, `pipeline_stages.txt` | tool versions and command; stage times (the bank `consensuses.clean.fa` is on therioserver; `*.fa` is not committed here) |

README made by `chiroptera/rhi_readme_20261202.py` from the files in this folder.
