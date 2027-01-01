set -euo pipefail
cd /home/toki/rhin/kramerov_20270101 || exit 1
source /home/toki/miniforge3/etc/profile.d/conda.sh; conda activate sinederella
T=/home/toki/refs/smallrna/hg19-tRNAs.fa
awk '/^>/' $T | awk '/Lys-TTT/' | wc -l > lys_ttt_count.txt
awk '/^>/' $T | awk '/Lys-TTT/{print substr($1,2)}' > lys_ttt_names.txt
awk -v want="tRNA-Ile-GAT-1-2 tRNA-Ile-AAT-5-3 tRNA-Lys-TTT-5-1 tRNA-Pro-CGG-2-1" 'BEGIN{n=split(want,w," "); for(i=1;i<=n;i++) W[w[i]]=1}
 /^>/{p=0; for(k in W) if(index($1,k"")>0 && substr($1,length($1)-length(k)+1)==k) p=1} p' $T > trna4.fa
awk '/^>/' trna4.fa
for q in heads_all cons_units; do
  ssearch36 -3 -m 8 -E 10 $q.fa $T > $q.vs_trna.m8 2>/dev/null
  esl-shuffle -d -N 20 --seed 42 $q.fa > $q.shuf.fa
  ssearch36 -3 -m 8 -E 10 $q.shuf.fa $T > $q.shuf.vs_trna.m8 2>/dev/null
done
M="mafft --localpair --maxiterate 1000 --ep 0.123 --nuc --preservecase --quiet --thread 16"
cat trna4.fa heads_sel.fa > heads_in.fa; $M heads_in.fa > heads_sel.aln.fa
awk '/^>/{p=($0 ~ /Ile-GAT-1-2/)} p' trna4.fa > ile.fa
cat ile.fa r1_sel.fa > r1_in.fa; $M r1_in.fa > r1_sel.aln.fa
wc -l *.m8; awk '/^>/{c++}END{print c}' heads_sel.aln.fa r1_sel.aln.fa
echo SERVER_DONE
