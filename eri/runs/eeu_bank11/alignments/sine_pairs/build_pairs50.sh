#!/bin/bash
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
set +u; source ~/miniforge3/etc/profile.d/conda.sh; conda activate sinederella; set -u
R=/home/toki/sine_runs/Eeu/bank11c/run_20261209_175858
cd /home/toki/tmp/grey_bank11c || exit 1
S=$R/step2/step2_output/sim_scores.tsv
# e2-1 then e2-1, same strand, gap 1-50; region = first copy start-50 .. second copy end+50, on the pair's strand
awk -F'\t' 'NR==FNR{s[$1]=$4; next} FILENAME==ARGV[2]{v[$4]=$7; next}
  $2=="e2-1" && $5=="e2-1" && $3==$6 && $7>=1 && $7<=50 && ($1 in s) && ($4 in s) {
   split($1,a,":"); split(a[2],b,"-"); sub(/\(.*/,"",b[2]); split($4,c,":"); split(c[2],d,"-"); sub(/\(.*/,"",d[2])
   st=$3; if(st=="+"){old=$1; new=$4} else {old=$4; new=$1}
   print a[1]"\t"b[1]"\t"d[2]"\t"st"\t"old"\t"new"\t"$7"\t"s[old]"\t"s[new]"\t"v[old]"\t"v[new] }' $S cp.bed adjpairs.tsv > e21pairs.tsv
echo "e2-1 -> e2-1 pairs: $(wc -l < e21pairs.tsv)"
shuf -n 50 --random-source=<(yes 7) e21pairs.tsv > pick50.tsv
awk -F'\t' 'BEGIN{OFS="\t"}{s=$2-50; if(s<0)s=0; g=$7; y=($9>$8?"2nd_younger":"1st_younger"); nm=$1":"$2"-"$3"("$4")|gap"g"|1st_"$10"_sim"$8"|2nd_"$11"_sim"$9"|"y; gsub(/@U@/,"_",nm); print $1,s,$3+50,nm,0,$4}' pick50.tsv > pick50.bed
bedtools getfasta -fi $R/genome.clean.fa -bed pick50.bed -s -nameOnly > pick50.fa
awk '/^>/{sub(/\([+-]\)$/,"")}{print}' pick50.fa > p.tmp && mv p.tmp pick50.fa
# reference: e2-1 consensus twice
awk '/^>/{p=($1==">e2-1")} p&&!/^>/{s=s $0} END{print ">e2-1_consensus_x2"; print s s}' $R/consensuses.clean.fa > ref.fa
head -c 300 ref.fa; echo
cat ref.fa pick50.fa > pairs50.in.fa
mafft --localpair --maxiterate 1000 --thread 8 --quiet pairs50.in.fa > pairs50.aln.fa
echo "aligned: $(awk '/^>/' pairs50.aln.fa | wc -l) seqs, width $(awk '/^>/{if(n)exit; n=1; next}{w+=length($0)}END{print w}' pairs50.aln.fa)"
awk -F'|' '/^>/{n[$5]++} END{for(k in n) print k, n[k]}' pairs50.aln.fa
