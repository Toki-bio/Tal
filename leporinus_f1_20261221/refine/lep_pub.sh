#!/usr/bin/env bash
# publish_run.sh on one refined run: $1 = lfr | mma
set -uo pipefail
trap 'echo "ERR line $LINENO $(date)"' ERR
B=/data/W/toki/conjectures_184_leporinus
H=$1
R=$(ls -dt $B/ref_$H/run_* | head -1)
cd $R || exit 1
export PATH=/data/V/toki/coseg_cmp/pybin:/data/V/toki/bin/SINEderella:/data/V/toki/bin:/usr/local/bin:$PATH:/data/V/toki/envs/jellyfish/bin
export THREADS=24 SD_AWK=$(command -v gawk) TMPDIR=$B/ref_$H/tmp
export RAW_ALN_BASE="https://raw.githubusercontent.com/Toki-bio/Tal/main/leporinus_f1_20261221/$H/alignments/"
echo "=== publish $H $R start $(date)"
bash /data/V/toki/bin/SINEderella/publish_run.sh "$R" "$H"; rc=$?
echo "publish $H exit $rc $(date)"; ls $R/results/alignments | wc -l
