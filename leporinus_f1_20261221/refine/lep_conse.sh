#!/usr/bin/env bash
set -euo pipefail
W=/data/W/toki/conjectures_184_leporinus
A=$W/full_lfr/run_20261221_112647/results/alignments
export PATH=/data/V/toki/coseg_cmp/pybin:/data/V/toki/bin:/usr/local/bin:$PATH
mkdir -p $W/refine; cd $W/refine || exit 1
: > refined.fa
printf "family\tcopies\tconse_cut\told_len\tnew_len\n" > refine_summary.tsv
for sf in SB_AC1 SB_AFC SB_AFC-3 SB_AvaIII SB_DANA SB_HpaI SB_UnaSINE1; do
  awk -v sf="$sf" '/^>/{keep = ($0 != ">" sf && $0 != ">" sf "_extended")} keep' $A/lfr_${sf}_top100.aln.fa > ${sf}.copies.aln.fa
  n=$(awk '/^>/{n++} END{print n}' ${sf}.copies.aln.fa)
  conse ${sf}.copies.aln.fa 35
  new=$(awk '!/^>/{gsub(/-/,""); s=s $0} END{print s}' ${sf}.copies.aln.fa.cons)
  old=$(awk -v sf="$sf" '/^>/{p=(substr($1,2)==sf); next} p{gsub(/-/,""); s=s $0} END{print s}' $W/full_lfr/run_20261221_112647/consensuses.clean.fa)
  printf ">%s_lfr\n%s\n" "$sf" "$new" >> refined.fa
  printf "%s\t%s\t%d\t%d\t%d\n" "$sf" "$n" $((n*35/100)) ${#old} ${#new} >> refine_summary.tsv
done
cat refine_summary.tsv
md5sum refined.fa
