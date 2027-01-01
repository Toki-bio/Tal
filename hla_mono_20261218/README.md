# hla_mono_20261218

*Hipposideros larvatus* (hla) on SINEderella main (6d4798f): the 31 consensuses of `../hla_add_20261218/` plus
`consensus_8seqs_mono` (286 nt), a monomer form of `r1_r2_r3_r3_C11` (a 608-nt trimer). Page with all tables: `index.html`
(numbers read by `make_page.py` in this folder, run from the Tal root).

Why: the owner saw that the C11 consensus was overextended for its copies. In `../hla_add_20261218/`, 9 of its 10 firm
copies were single units of 157-300 nt. A monomer consensus was built with `sine_consensus.sh` from 8 copies (7 of the
firm C11 copies that fit it best, and 1 soft copy) and added with
`SINEderella --add mono8_add.fa --run run_add_20261218_121526 --families families34_hla.tsv`. Only copies hit by the new
consensus were voted again. Then flank scan stages 1-7, `publish_run.sh` and `pack_final_tal.sh`.

- Server: therioserver `/home/toki/rhin/rerun_main_20261218/addrun/run_add_20261218_205622` (made from `run_add_20261218_121526`);
  monomer build `/home/toki/rhin/rerun_main_20261218/c11mono/`; post-run chain `/home/toki/rhin/rerun_main_20261218/hla_mono_20261218/post.sh`
  (2026-12-18 21:42 to 2026-12-19 00:05, server time). Code `/home/toki/SINEderella_main_20261218` (main 6d4798f).
- Search-hit alignment of the new consensus (top 100 hits by bitscore): `../hla_add_20261218/mono_check/`.

## Results (from `index.html`)

- Verdicts: 260,357 copies; 189,306 SINE, 56,076 grey, 14,975 not SINE (previous run: 189,131 / 56,085 / 15,076).
- `consensus_8seqs_mono`: 97 firm copies (66 SINE, 20 grey, 11 not SINE), 607 soft, leak 47.42 %, flank verdict interspersed.
  Rebuild check: DIVERGED, 270 nt rebuilt from its 97 firm copies against 286 nt in the bank, 24 mismatches.
- `r1_r2_r3_r3_C11`: firm copies 10 -> 4.
- Largest firm changes: consensus_386seqs +208, consensus_386seqs_ins -86, r6_hla -50.
- Of the 97 firm copies of the new subfamily, 36 were firm r6_hla before, 13 were not in the previous list,
  7 were C11, 7 r8_hla; the rest firm or rejected copies of r5_r5_P48_hla, r5_r3_P34_hla, r5_r6_long_hla.

Not traced yet: the 4 remaining C11 firm copies; the `add_mono.log` line FLANK_VERDICT not_SINE=16559, which does not
match `loci_verdict.tsv` (14,975). Notes: `C:\work\Raks_COI\results\hla_split386\README.md`.

## Contents

Same layout as `../hla_add_20261218/README.md` (report, verdicts, alignments, flank scan, audits, bank, manifest).

Name: `r6_hla` was called `r5_r6_short_hla` until 2027-01-01 (it is a single r6 unit). Renamed in this folder, file names included;
the run on the server keeps the old name.

Name: `r5_r3_hla020` was called `r1_r3_P1_hla020` until 2027-01-01 (its first unit is of r5 type, not r1). Renamed in this folder, file names included; the run on the server keeps the old name.
