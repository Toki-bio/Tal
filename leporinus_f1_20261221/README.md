# leporinus_f1_20261221

SINEs in both haplotype assemblies of the *Megaleporinus macrocephalus* x *Leporinus friderici* F1 hybrid
(GCA_062087850.1 maternal, GCA_062087848.1 paternal), SINEderella main 832de02, with bony-fish SINEBase consensuses
refined on *L. friderici*. Page: `index.html` (numbers read by `make_page.py`, run from the Tal root).

How:
- First run of the 18 SINEBase fish consensuses (`refine/fish18.fa`) on *L. friderici*.
- `conse` 35 % once on each family's step8a top-100 plate, cut at the span of step8a's extended row, which equals the old consensus span in this run.
- AFC-3 and AvaIII dropped as duplicates of AFC and UnaSINE1.
- bank16 (`refine/bank16.fa`) run on both haplotypes, then `publish_run.sh`.

Server: KIT `/data/W/toki/conjectures_184_leporinus/` (runs `ref_lfr/run_20261221_124837`, `ref_mma/run_20261221_124839`;
first run `full_lfr/run_20261221_112647`; scripts in `refine/`).

Notes and decisions: `C:\work\Raks_COI\research_notes\conjectures_2026-12-21\README.md`. Background: conjecture 184
(A-to-G tracts in SINEs of hybrids), not tested yet.
