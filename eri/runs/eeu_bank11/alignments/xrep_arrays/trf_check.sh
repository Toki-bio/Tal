#!/bin/bash
# TRF (patched) on each of the 97 xrep2 array regions: does TRF also see an array (>=5 copies) covering >=50 % of the copy?
set -euo pipefail
trap 'echo "ERR line $LINENO: $BASH_COMMAND" >&2' ERR
set +u; source ~/miniforge3/etc/profile.d/conda.sh; conda activate sinederella; set -u
export LC_ALL=C
R=/home/toki/sine_runs/Eeu/bank11c/run_20261209_175858
TRF=/home/toki/tmp/trf_study/build_patched/src/trf_patched
W=/home/toki/tmp/xrep_bank11c
cd $W || exit 1
mkdir -p trfchk; cd trfchk || exit 1
: > trf_rows.bed
cut -f3 ../sel_class.tsv | sort -u > regions.txt
while read -r reg; do
  samtools faidx $R/genome.clean.fa "$reg" > r.fa
  c=${reg%%:*}; off=${reg##*:}; off=${off%%-*}
  $TRF r.fa 2 7 7 80 10 50 2000 -h -ngs 2>/dev/null | awk -v c=$c -v o=$off 'BEGIN{OFS="\t"} !/^@/ && NF>=14 {print c, o+$1-2, o+$2-1, $3, $4, $14}' >> trf_rows.bed || true
done < regions.txt
sort -k1,1 -k2,2n trf_rows.bed > trf_rows.s.bed; wc -l < trf_rows.s.bed
awk -F'\t' 'BEGIN{OFS="\t"} {n=$1; i=match(n,/:[0-9]+-[0-9]+\(/); c=substr(n,1,i-1); s=substr(n,i+1); sub(/\(.*/,"",s); split(s,a,"-"); print c, a[1]-1, a[2], $1, $2, $4}' ../sel_class.tsv | sort -k1,1 -k2,2n > copies97.bed
awk -F'\t' '$5>=5' trf_rows.s.bed > trf5.bed
bedtools intersect -a copies97.bed -b trf5.bed -f 0.5 -wo | awk -F'\t' 'BEGIN{OFS="\t"} {k=$4; if(!(k in b)||$NF>b[k]){b[k]=$NF; r[k]=$5"\t"$6"\t"$10"\t"$11"\t"$9-$8}} END{for(k in r) print k, r[k]}' > trf_confirmed.tsv
echo "copies with a TRF array (>=5 copies) over >=50 % of the copy: $(wc -l < trf_confirmed.tsv) of $(wc -l < copies97.bed)"
echo "== by subfamily: confirmed / all"
awk -F'\t' 'NR==FNR{y[$2]++; next}{a[$5]++} END{for(k in a) print k, y[k]+0, a[k]}' trf_confirmed.tsv copies97.bed | sort
echo "== confirmed rows: copy, subfamily, xrep period, TRF period, TRF copies, TRF array bp"
sort -k2,2 trf_confirmed.tsv | head -60
echo DONE
