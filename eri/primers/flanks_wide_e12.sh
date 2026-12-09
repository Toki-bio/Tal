#!/bin/bash
set -euo pipefail
set +u; source ~/miniforge3/etc/profile.d/conda.sh; conda activate sinederella; set -u
G=/home/toki/tmp/gymnure_keratin/genomes/EEU_pri.fa
O=/home/toki/tmp/eri_primer_flanks
cd "$O" || exit 1
samtools faidx "$G" NC_080166.1:97085663-97095844 | awk 'NR==1{print ">Eri1-2_5kb NC_080166.1:97085663-97095844(+) SINE=NC_080166.1:97090663-97090844 flank=5000"; next}{printf "%s", $0} END{print ""}' > flanks_e12_5000.fa
awk '!/^>/{s=0; for(j=1;j<=length($0)+1;j++){c=substr($0,j,1); up=(c~/[ACGT]/); if(up&&!s)s=j; if(!up&&s){if(j-s>=20)printf "upper %d-%d (%d bp)\n",s,j-1,j-s; s=0}}}' flanks_e12_5000.fa
