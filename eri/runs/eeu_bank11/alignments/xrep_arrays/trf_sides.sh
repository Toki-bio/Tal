set -euo pipefail
set +u; source ~/miniforge3/etc/profile.d/conda.sh; conda activate sinederella; set -u
export LC_ALL=C
cd /home/toki/tmp/xrep_bank11c/trfchk || exit 1
# TRF arrays (>=5 copies, period>=20) within 50 bp of the copy ends, left and right (genome orientation)
awk -F'\t' '$5>=5 && $4>=20' trf_rows.s.bed > trf5p20.bed
awk -F'\t' 'BEGIN{OFS="\t"}{print $1,($2>300?$2-300:0),$2,$4,$5,"L"; print $1,$3,$3+300,$4,$5,"R"}' copies97.bed | sort -k1,1 -k2,2n > ends.bed
bedtools intersect -a ends.bed -b trf5p20.bed -u | awk -F'\t' '{s[$4]=s[$4] $6} END{for(k in s) print k"\t"s[k]}' > sides.tsv
awk -F'\t' 'NR==FNR{s[$1]=$2; next}{x=s[$4]; c=(x ~ /L/ && x ~ /R/)?"both_sides":(x!=""?"one_side":"none"); n[c]++; m[$5"\t"c]++} END{for(k in n) print "ALL", k, n[k]; for(k in m) print k, m[k]}' sides.tsv copies97.bed | sort
awk -F'\t' 'NR==FNR{s[$1]=$2; next}{x=s[$4]; c=(x ~ /L/ && x ~ /R/)?"both_sides":(x!=""?"one_side":"none"); print $4"\t"$5"\t"c}' sides.tsv copies97.bed > ../aln/sides97_300.tsv
