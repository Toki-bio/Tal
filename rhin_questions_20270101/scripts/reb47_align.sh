set -euo pipefail
cd /home/toki/rhin/kramerov_20270101 || exit 1
source /home/toki/miniforge3/etc/profile.d/conda.sh; conda activate sinederella
R=/home/toki/rhin/rerun_main_20261218/addrun/run_add_20261218_205622
for r in a b c; do echo "== $r"; cat reb47/$r/final_consensus.fasta; cat reb47/$r/status.txt; done
awk '/^>/{p=($1==">consensus_47seqs")||($1==">consensus_28seqs")}p' $(find -L $R -maxdepth 2 -name consensuses.clean.fa -print -quit) > old.fa
{ awk '/^>/{p=($1==">consensus_47seqs")}p{if(/^>/)print ">consensus_47seqs_current";else print}' old.fa; echo ">consensus_47seqs_rebuilt"; awk '!/^>/' reb47/a/final_consensus.fasta; } > two.fa
# support per column: 1000 check copies, direct alignment, plurality
mafft --auto --nuc --thread 20 --quiet reb47_check.fa > chk.aln &
{ cat two.fa; awk '/^>/{p=($1==">consensus_28seqs")}p' old.fa; cat reb47_show.fa; } > v.in.fa
mafft --localpair --maxiterate 1000 --ep 0.123 --nuc --thread 16 --quiet v.in.fa | awk '/^>/{if(n++)print "";print;next}{printf "%s",toupper($0)}END{print ""}' > p1_cons47_rebuilt.aln.fa &
# which version fits copies better: independent random sample of ALL firm cons_47 copies
awk '/^>/{h=$1;next}{s[h]=s[h] $0}END{srand(5);for(h in s)if(rand()<0.15){split(h,a,"|");print a[1]"\n"s[h]}}' $R/results/subfamilies/consensus_47seqs.fasta > all47.fa
ssearch36 -3 -T 16 -m 8 -E 100 -b 100000 -d 0 two.fa all47.fa > two.m8 2>/dev/null
wait
awk '/^>/{n++;next}{s[n]=s[n] toupper($0)}END{L=length(s[1]);for(j=1;j<=L;j++){delete c;g=0;for(i=1;i<=n;i++){x=substr(s[i],j,1);if(x=="-")g++;else c[x]++}b="";m=0;for(x in c)if(c[x]>m){m=c[x];b=x}if(m>=n*0.5){o=o b;f=f sprintf("%s%d ",b,100*m/n)}}print ">plain_majority_1000_other_copies\n" o;print f}' chk.aln
awk '{if($12>b[$1,$2])b[$1,$2]=$12;q[$2]=1}END{for(k in q){o=b["consensus_47seqs_current",k];r=b["consensus_47seqs_rebuilt",k];if(!o||!r){z++;continue}n++;d+=r-o;if(r>o)u++;else if(r<o)w++;else e++}print "all firm 47 sample",n,"rebuilt better",u,"current better",w,"equal",e,"mean gain bits",d/n,"one missing",z+0}' two.m8
