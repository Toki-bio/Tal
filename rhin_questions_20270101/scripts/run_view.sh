set -euo pipefail
cd /home/toki/rhin/kramerov_20270101/view || exit 1
source /home/toki/miniforge3/etc/profile.d/conda.sh; conda activate sinederella
T=/home/toki/refs/smallrna/hg19-tRNAs.fa
one(){ n=$1
 awk 'FNR==NR{if(/^>/){split(substr($1,2),a,"tRNA-");k=a[2]}else s[k]=s[k] toupper($0);next} /^>@/{k=substr($0,3);print ">tRNA-" k "_human\n" s[k];getline;next} 1' $T v_$n.ref.fa > $n.r.fa
 P="--localpair --maxiterate 1000 --ep 0.123 --nuc --preservecase --quiet --thread 6"
 cat $n.r.fa v_$n.add.fa > $n.in.fa; mafft $P $n.in.fa > $n.aln.fa; echo "$n $(awk '/^>/{c++}END{print c}' $n.aln.fa)"; }
for n in p1_cons47_cons28 p1_cons386 p1_left_right_units p1_r5r6short_vs_r6 p2_insertion p3_r1; do one $n & done; wait
