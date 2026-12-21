#!/usr/bin/env bash
# bank16 on both haplotypes of the Leporinus F1: $1 = lfr | mma
set -uo pipefail
trap 'echo "ERR line $LINENO $(date)"' ERR
B=/data/W/toki/conjectures_184_leporinus
H=$1
cd $B || exit 1
export PATH=/data/V/toki/coseg_cmp/pybin:/data/V/toki/bin/SINEderella:/data/V/toki/bin:/usr/local/bin:$PATH:/data/V/toki/envs/jellyfish/bin
export THREADS=24 SD_AWK=$(command -v gawk) EXTEND_AWK=$(command -v gawk) FS9_CONF_AWK=$(command -v gawk)
mkdir -p ref_$H/tmp; cd ref_$H || exit 1
ln -sf ../genomes/$H.fna $H.fa; cp ../refine/bank16.fa .
export TMPDIR=$B/ref_$H/tmp
echo "=== ref_$H start $(date) code $(git -C /data/V/toki/bin/SINEderella log -1 --format=%h)"
bash /data/V/toki/bin/SINEderella/SINEderella $H.fa bank16.fa > sinederella.log 2>&1; rc=$?
echo "ref_$H exit $rc $(date) run $(ls -dt $PWD/run_* | head -1)"
