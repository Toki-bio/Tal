#!/bin/bash
# Extract two SINE copies with +-1000 bp flanks for primer design; keep genome soft-mask case.
set -euo pipefail
set +u; source ~/miniforge3/etc/profile.d/conda.sh; conda activate sinederella; set -u
G=/home/toki/tmp/gymnure_keratin/genomes/EEU_pri.fa
O=/home/toki/tmp/eri_primer_flanks
mkdir -p "$O"; cd "$O" || exit 1
F=1000
# name chrom start end strand (coordinates from the owner's headers)
printf 'Eri1-2\tNC_080166.1\t97090663\t97090844\t+\nEri2-1\tNC_080174.1\t4079332\t4079527\t-\n' > loci.tsv
: > flanks.fa
while IFS=$'\t' read -r n c s e st; do
  a=$((s-F)); b=$((e+F))
  if [ "$st" = "-" ]; then
    samtools faidx -i "$G" "$c:$a-$b" | awk -v h=">$n $c:$a-$b($st) SINE=$c:$s-$e flank=$F" 'NR==1{print h; next}{printf "%s", $0} END{print ""}' >> flanks.fa
  else
    samtools faidx "$G" "$c:$a-$b" | awk -v h=">$n $c:$a-$b($st) SINE=$c:$s-$e flank=$F" 'NR==1{print h; next}{printf "%s", $0} END{print ""}' >> flanks.fa
  fi
done < loci.tsv
awk '/^>/{h=$1; next}{print h, length($0)}' flanks.fa
