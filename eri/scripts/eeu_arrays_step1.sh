#!/bin/bash
set -euo pipefail
R=/home/toki/sine_runs/Eeu/bank10/run_20261127_205519
S=$R/genome.clean_step1/searches
O=/home/toki/tmp/eeu_arrays; mkdir -p $O; cd $O || exit 1
echo "== satellites.log (tail)"; tail -15 $R/genome.clean_step1/satellites.log
echo "== array_flag.tsv"; cat $R/results/array_flag.tsv
echo "== satellites dir"; ls $R/genome.clean_step1/satellites | head
for Q in e1-2 e1-4 e2-2; do
  B=$S/gen-consensuses.clean.part_$Q.bed.before_satellites
  A=$S/gen-consensuses.clean.part_$Q.bed
  echo "== $Q  head:"; head -2 $B
  echo "hits before_satellites $(wc -l < $B)  after $(wc -l < $A)"
  sort -k1,1 -k2,2n $B > $Q.sorted.bed
  awk -v Q=$Q 'BEGIN{OFS="\t"}
    $1==pc { d=$2-ps; n++;
      if(d<200)b1++; else if(d<500)b2++; else if(d<1000)b3++; else if(d<2000)b4++; else if(d<5000)b5++; else if(d<10000)b6++; else b7++;
      if(d<5000) per[int(d/10)*10]++
      if(d<=2000){run++} else {if(run+1>=3) inrun+=run+1; if(run+1>=10) inrun10+=run+1; run=0}
    }
    $1!=pc { if(run+1>=3) inrun+=run+1; if(run+1>=10) inrun10+=run+1; run=0 }
    {pc=$1; ps=$2; tot++}
    END{ if(run+1>=3) inrun+=run+1; if(run+1>=10) inrun10+=run+1;
      printf "%s hits %d | next-hit start distance: <200 %.1f%%  200-500 %.1f%%  0.5-1k %.1f%%  1-2k %.1f%%  2-5k %.1f%%  5-10k %.1f%%  >10k %.1f%%\n", Q,tot,100*b1/n,100*b2/n,100*b3/n,100*b4/n,100*b5/n,100*b6/n,100*b7/n
      printf "%s hits in runs (step<=2kb) of >=3: %.1f%%  of >=10: %.1f%%\n", Q,100*inrun/tot,100*inrun10/tot
      for(k in per) print k, per[k] > (Q ".period_hist.tsv") }' $Q.sorted.bed
  echo "$Q top distances (10-bp bins, <5kb):"; sort -k2,2nr $Q.period_hist.tsv | head -6 | awk '{printf "  %s-%s bp: %s\n",$1,$1+9,$2}'
done
