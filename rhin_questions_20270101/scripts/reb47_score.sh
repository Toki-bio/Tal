cd /home/toki/rhin/kramerov_20270101 || exit 1
source /home/toki/miniforge3/etc/profile.d/conda.sh; conda activate sinederella
# raw Smith-Waterman scores (-m 10), both versions against the same random sample of firm consensus_47seqs copies (all47s.fa: name#step)
for v in current rebuilt; do
 awk -v v=$v '/^>/{p=($1==">consensus_47seqs_" v)}p' two.fa > q_$v.fa
 ssearch36 -3 -T 20 -z -1 -m 10 -E 1000000 -b 100000 -d 100000 q_$v.fa all47s.fa 2>/dev/null | awk -v v=$v '/^>>k/{h=substr($1,3)}/^; sw_(s-w opt|score|raw)/{}/^; s[wW]_(opt|score|s-w)/{if(h!=""){x=$NF;if(x+0>m[h]+0)m[h]=x}}END{for(k in m)print v"\t"k"\t"m[k]}' > s_$v.tsv &
done; wait
wc -l s_current.tsv s_rebuilt.tsv; awk 'NR<3' s_current.tsv
awk -F'\t' '{if($1=="current")o[$2]=$3;else r[$2]=$3}END{for(k in o)if(k in r){split(k,s,"#");g=(s[2]=="11111")?"last step":"earlier steps and other";n[g]++;t=r[k]-o[k];d[g]+=t;if(t>0)u[g]++;else if(t<0)w[g]++;else e[g]++}for(g in n)printf "%s: %d copies, rebuilt better %d, current better %d, equal %d, mean raw score gain %.1f\n",g,n[g],u[g],w[g],e[g],d[g]/n[g]}' s_current.tsv s_rebuilt.tsv
ssearch36 -3 -z -1 -m 10 q_current.fa all47s.fa -E 1000000 -b 2 -d 2 2>/dev/null | awk '/^; s/' | awk 'NR<8'
