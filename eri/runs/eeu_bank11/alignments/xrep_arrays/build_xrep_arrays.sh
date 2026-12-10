#!/bin/bash
# 97 SINE-verdict copies inside xrep2 arrays (>=5 units, period >=20): array context + alignments per subfamily
set -euo pipefail
trap 'echo "ERR line $LINENO: $BASH_COMMAND" >&2' ERR
set +u; source ~/miniforge3/etc/profile.d/conda.sh; conda activate sinederella; set -u
export LC_ALL=C
R=/home/toki/sine_runs/Eeu/bank11c/run_20261209_175858
G=$R/genome.clean.fa
W=/home/toki/tmp/xrep_bank11c
cd $W || exit 1
F=300
awk '/^>/' $R/consensuses.clean.fa | head -12
# best-overlapping array (period >= 20) per SINE copy
bedtools intersect -a inside.bed -b t5.bed -f 0.5 -wo | awk -F'\t' '$6=="SINE" && $12>=20 {k=$4; if(!(k in ov) || $NF>ov[k]){ov[k]=$NF; r[k]=$0}} END{for(k in r) print r[k]}' | sort -k5,5 -k1,1 -k2,2n > sel.tsv
wc -l < sel.tsv
# class: array overhang beyond the copy, in bp, left and right
awk -F'\t' 'BEGIN{OFS="\t"} {L=$2-$8; Rr=$9-$3; if(L<0)L=0; if(Rr<0)Rr=0; cls=(L>=$12 || Rr>=$12)?"extends_beyond_copy":"within_copy";
  print $4,$5,$7":"$8"-"$9,$12,$11,L,Rr,cls}' sel.tsv > sel_class.tsv
echo "== subfamily x class"; awk -F'\t' '{c[$2"\t"$8]++} END{for(k in c) print k"\t"c[k]}' sel_class.tsv | sort
mkdir -p aln
for sf in $(cut -f5 sel.tsv | sort -u); do
  o=aln/xarr_$sf.fa; : > $o
  awk -v s="$sf" 'BEGIN{RS=">"; FS="\n"} NR>1{split($1,h," "); if(h[1]==s){printf ">%s_consensus\n", s; for(i=2;i<=NF;i++) printf "%s", $i; print ""}}' $R/consensuses.clean.fa >> $o
  awk -F'\t' -v s="$sf" -v F=$F 'BEGIN{OFS="\t"} $5==s {st=$2-F; if(st<0)st=0; strand=substr($4,length($4)-1,1);
     # array position relative to the extracted piece, on the copy strand
     print $1, st+1, $3+F, strand, $4, $8, $9, $12, $11}' sel.tsv | while IFS=$'\t' read -r c a b str name as ae per units; do
     len=$((b-a+1)); ra=$((as-a+2)); rb=$((ae-a+1)); [ $ra -lt 1 ] && ra=1; [ $rb -gt $len ] && rb=$len
     if [ "$str" = "-" ]; then t=$ra; ra=$((len-rb+1)); rb=$((len-t+1)); fi
     hdr=">${name}|array_${ra}-${rb}_of_${len}|period_${per}|units_${units}"
     if [ "$str" = "-" ]; then samtools faidx -i $G "$c:$a-$b"; else samtools faidx $G "$c:$a-$b"; fi | awk -v h="$hdr" 'NR==1{print h; next}{print}' >> $o
  done
  n=$(awk '/^>/' $o | wc -l)
  mafft --quiet --thread 8 --localpair --maxiterate 100 --adjustdirection $o > aln/xarr_$sf.aln.fa
  echo "$sf: $n sequences"
done
ls -la aln
echo DONE
