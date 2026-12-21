#!/usr/bin/env bash
# Refined bank (5 refined Leporinus consensuses + 11 unrefined originals) on the toy chromosome; M. macrocephalus unpacked meanwhile.
set -uo pipefail
trap 'echo "ERR line $LINENO $(date)"' ERR
B=/data/W/toki/conjectures_184_leporinus
cd $B || exit 1
export PATH=/data/V/toki/coseg_cmp/pybin:/data/V/toki/bin/SINEderella:/data/V/toki/bin:/usr/local/bin:$PATH:/data/V/toki/envs/jellyfish/bin
export THREADS=40 SD_AWK=$(command -v gawk) EXTEND_AWK=$(command -v gawk) FS9_CONF_AWK=$(command -v gawk)
# bank: refined AC1, DANA, AFC, HpaI, UnaSINE1 (AFC-3_lfr = AFC_lfr 100 %, AvaIII_lfr = UnaSINE1_lfr 99.3 %: dropped); originals of the 7 refined families removed
awk '/^>/{p = ($1 !~ /^>SB_(AFC-3|AvaIII)_lfr$/)} p' refine/refined_trim.fa > refine/bank16.fa
awk '/^>/{n=substr($1,2); p = (n !~ /^SB_(AC1|AFC|AFC-3|AvaIII|DANA|HpaI|UnaSINE1)$/)} p' toy/fish18.fa >> refine/bank16.fa
echo "bank16: $(awk '/^>/{printf "%s ", substr($1,2)}' refine/bank16.fa)"
( gzip -dc genomes/GCA_062087850.1_M.macrocephalus_mat_genomic.fna.gz > genomes/mma.fna.tmp && mv genomes/mma.fna.tmp genomes/mma.fna && echo "mma unpacked $(date) $(awk '/^>/{n++} !/^>/{b+=length($0)} END{print n" seqs "b" bp"}' genomes/mma.fna)" ) &
mkdir -p toy_ref/tmp; cd toy_ref || exit 1
ln -sf ../toy/chr1.fa chr1.fa; cp ../refine/bank16.fa .
export TMPDIR=$B/toy_ref/tmp
echo "=== toy_ref start $(date) code $(git -C /data/V/toki/bin/SINEderella log -1 --format=%h)"
bash /data/V/toki/bin/SINEderella/SINEderella chr1.fa bank16.fa > sinederella.log 2>&1; rc=$?
echo "toy_ref exit $rc $(date) run $(ls -dt $PWD/run_* | head -1)"
wait
