#!/usr/bin/env bash
set -euo pipefail
trap 'echo "ERR line $LINENO rc $?"' ERR
R=/data/W/toki/conjectures_184_leporinus/full_lfr/run_20261221_112647
cd $R || exit 1
export PATH=/data/V/toki/coseg_cmp/pybin:/data/V/toki/bin/SINEderella:/data/V/toki/bin:/usr/local/bin:$PATH
export TMPDIR=/data/W/toki/conjectures_184_leporinus/tmp8a THREADS=32 SD_AWK=gawk
mkdir -p $TMPDIR
S2=$(ls -dt step2/step2_output* | head -1); echo "step2 dir $S2"
ls -la $S2/boundary_refinement.tsv $S2/verdict_chain.done 2>&1 || true
echo "run's own step8a? $(ls step8a* 2>/dev/null)"
bash /data/V/toki/bin/SINEderella/step8a_extract_alignments.sh "$R" lfr
echo "step8a rc $? $(date)"
