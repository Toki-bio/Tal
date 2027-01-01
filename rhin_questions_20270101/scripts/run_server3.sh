set -euo pipefail
cd /home/toki/rhin/kramerov_20270101 || exit 1
source /home/toki/miniforge3/etc/profile.d/conda.sh; conda activate sinederella
T=/home/toki/refs/smallrna/hg19-tRNAs.fa
ssearch36 -3 -m 8 -E 10 repair.fa $T > repair.vs_trna.m8 2>/dev/null
esl-shuffle -d -N 200 --seed 42 repair.fa > repair.shuf.fa
ssearch36 -3 -m 8 -E 10 repair.shuf.fa $T > repair.shuf.vs_trna.m8 2>/dev/null
echo "query best bits | Ile bits | Lys | Pro | Ser | null max of 200 | null 95 pct"
awk 'FNR==NR{q=$1;sub(/-shuffled-[0-9]+$/,"",q);if($12>m[$1])m[$1]=$12;own[$1]=q;next}
 FNR==1{for(k in m){q=own[k];n[q]++;v[q,n[q]]=m[k]} }
 {split($2,a,"tRNA-");split(a[2],b,"-");i=b[1]; if($12>B[$1]){B[$1]=$12;G[$1]=a[2]} if($12>I[$1,i])I[$1,i]=$12; if(!s[$1]++)o[++z]=$1}
 END{for(j=1;j<=z;j++){q=o[j];N=n[q];for(x=1;x<=N;x++){t=v[q,x];for(y=x-1;y>0&&w[y]>t;y--)w[y+1]=w[y];w[y+1]=t} print q"\t"G[q]"\t"B[q]"\t"I[q,"Ile"]"\t"I[q,"Lys"]"\t"I[q,"Pro"]"\t"I[q,"Ser"]"\t"w[N]"\t"w[int(N*0.95)]}}' repair.shuf.vs_trna.m8 repair.vs_trna.m8 > repair.tsv
cat repair.tsv
