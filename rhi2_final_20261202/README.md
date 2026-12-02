# rhi2_final_20261202

*Rhinolophus hipposideros* (rhi), hap2 of the DToL assembly mRhiHip2 (`GCA_964194215.2`, mRhiHip2.hap2.2; mitogenome removed),
run identical to `rfe_final_20261115` and `rsi_final_20261102`: SINEderella main f2457a8, bank `bank21_nor1` (the *Rhinolophus
sinicus* bank, 21 consensuses), families as `rsi_families_nor1.tsv` (Rhin, MEG); regular search, composite-piece search, end
extension, unit/composite vote rule, 5' flank mask, border loop with the junction design. therioserver
`/home/toki/rhin/rhi2_final_20261202/` (genome `/home/toki/rhin/genomes/rhi2.fna`, launcher
`/home/toki/rhin/final_bank_20261026/launch_final_20261102.sh`, code `/home/toki/SINEderella_main_20261102`); flank scan stages
1-7 and the report rebuild as for rfe_final_20261115. The other haplotype is `rhi_final_20261202`.

- Run: start 2026-12-02 13:57:47; done 2026-12-02 15:50:45.

## Verdicts (every copy; `loci_verdict.tsv.gz`, rules SINEderella `docs/VERDICTS.md`)

| | copies |
|---|---|
| copies in the list | 69,470 |
| assigned to a subfamily | 62,926 |
| SINE loci (all copies) | 50,056 |
| grey zone (all copies) | 12,330 |
| not SINE (all copies) | 7,084 |

Copies without a subfamily are listed as not SINE in this table, partial copies included (below).

Per family (copies assigned to a subfamily):

| family | subfamilies with copies | assigned | SINE | grey | not SINE |
|---|---|---|---|---|---|
| MEG | 4 | 715 | 63 | 652 | 0 |
| Rhin | 17 | 62,211 | 49,993 | 11,678 | 540 |

## Family roll-up and partial copies (`family_view/`)

| family | copies | subfamily-firm | near tie | family only | not firm |
|---|---|---|---|---|---|
| MEG | 768 | 715 | 16 | 53 | 0 |
| Rhin | 68,702 | 62,211 | 3,844 | 6,487 | 4 |

Partial copies: 4,414 rows in `partial_copies.tsv`; 98 stretches (`partial_stretches.tsv`). Largest stretches:

| stretch | copies | median length | spans |
|---|---|---|---|
| Rhin_partial1 | 2,559 | 98 | r1_r3_P1:1-98, r1_r3_P2:1-98 |
| Rhin_partial2 | 357 | 105 | r10_r8_P18:293-426, r10_r8_P18del:147-253 |
| Rhin_partial3 | 160 | 113 | r1_r3_P2:174-286, r1_r3_P1:318-429 |
| Rhin_partial4 | 123 | 141 | r1_r2_r3_r3_C11:1-145, r1_r3_P1:1-142 |
| Rhin_partial5 | 87 | 202 | r1_r3_P1:1-202, r1_r2_r3_r3_C11:1-193 |
| Rhin_partial6 | 78 | 271 | r1_r2_r3_r3_C11:335-607, r1_r3_P1:199-447 |
| Rhin_partial7 | 66 | 73 | r10_r8_P18del:1-76, r10_19seqs:1-71 |
| Rhin_partial8 | 64 | 156 | r1_r3_P1:275-429, r1_r3_P2:136-286 |

## Contents
| Path | What |
|---|---|
| `report.html` | full report |
| `flank_verdict.tsv` | per-subfamily verdicts (the per-copy `loci_verdict.tsv.gz` is on therioserver; `*.gz` is not committed here) |
| `family_view/` | family roll-up per copy, partial copies, stretches, the composite stretches searched in step 1 |
| `alignments/` | plates (SINE loci, topped up with grey copies marked [grey]) |
| `alignments/rhi2_all_copies_subfam30k.aln.fa` | step 1 SubFam: 600 chunk consensuses of 30,000 random copies of all subfamilies, aligned with the bank consensuses |
| `end_extension/` | step 1 end extension: per group and side (`ends_extension.tsv`), every moved locus (`loci_extended.tsv`) |
| `trna_plates/` | each consensus against its best tRNA gene (SINEderella `tools/trna_plates.py`) |
| `continuation/`, `flankscan/` | continuation check; flank scan stages 1-7 |
| `assignment_stats.tsv`, `summary.by_subfam.tsv` | per-consensus numbers |
| `flank_twins.tsv`, `array_flag.tsv`, `satellites/` | flank twins, tandem-array share, satellite screen |
| `length_variants/`, `consensus_audit/` | length-version test; each consensus rebuilt from its copies |
| `composite_units.tsv`, `consensus_blocks.tsv`, `unit_rule_*.tsv` | composites read as units; the bank as blocks; unit/composite vote rule |
| `manifest.txt`, `pipeline_stages.txt` | tool versions and command; stage times (the bank `consensuses.clean.fa` is on therioserver; `*.fa` is not committed here) |

README made by `chiroptera/rhi_readme_20261202.py` from the files in this folder.
