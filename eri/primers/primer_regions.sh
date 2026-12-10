#!/bin/bash
# Plain FASTA for primer design: each copy extended to the nearest unmasked (non-repeat) blocks.
# Eri1-2 (+): 97084463-97094580 = from the 421-bp unmasked block left of the SINE to the end of the patchy unmasked
#   blocks on the right (flanks_e12_5000.fa positions 7925-8918). Eri2-1 (-): +-1000 already reaches unmasked
#   sequence on both sides (flanks_1000.fa). Genome soft-mask case kept (lowercase = repeat).
set -euo pipefail
set +u; source ~/miniforge3/etc/profile.d/conda.sh; conda activate sinederella; set -u
G=/home/toki/tmp/gymnure_keratin/genomes/EEU_pri.fa
O=/home/toki/tmp/eri_primer_flanks
mkdir -p "$O"; cd "$O" || exit 1
{ samtools faidx "$G" NC_080166.1:97084463-97094580 | awk 'NR==1{print ">Eri1-2 NC_080166.1:97084463-97094580(+) your copy at 6152-6452"; next}{print}'
  samtools faidx -i "$G" NC_080174.1:4078332-4080527 | awk 'NR==1{print ">Eri2-1 NC_080174.1:4078332-4080527(-) your copy at 951-1265"; next}{print}'
} > eri_primer_regions.fa
awk '/^>/{if(h)print h, n; h=$1; n=0; next}{n+=length($0)} END{print h, n}' eri_primer_regions.fa
