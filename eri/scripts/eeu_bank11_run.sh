#!/bin/bash
# E. europaeus bank11 (bank10 minus e1-4, e2-2) on the wider satellite mask (satmask2), sear with the ssearch36 store fix. Tests first (fresh clone, toy + pytest), then run.
set -uo pipefail
trap 'echo "== ERR line $LINENO rc=$? $(date "+%F %T")"' ERR
Q=/home/toki/sine_runs/Eeu/bank11c; C=/home/toki/SINEderella_b9228fc
G=/home/toki/satpipe_eeu/satmask2/EEU_pri.satmask2.fa
RAW=https://raw.githubusercontent.com/Toki-bio/Tal/main/eri/runs/eeu_bank11/alignments/
cd $Q || exit 1
set +u; source ~/miniforge3/etc/profile.d/conda.sh; conda activate sinederella; set -u
export TMPDIR=$HOME/tmp
export TRNA_REF=/home/toki/refs/smallrna/hg19-tRNAs.fa RFAM_CM=/home/toki/refs/smallrna/Rfam.cm RNATOOLS_BIN=/home/toki/miniforge3/envs/rnatools/bin
{
echo "== tests start $(date '+%F %T')"
if [ ! -d $C ]; then git clone -q https://github.com/Toki-bio/SINEderella.git $C && git -C $C checkout -q b9228fc || { echo "== clone failed"; touch $Q/FAILED; exit 1; }; fi
echo "== code $(git -C $C log -1 --format=%h)"
( cd $C && SD=$C bash tests/toy/run_toy.sh ) > $Q/toy.log 2>&1; t=$?; f=$(awk '/^FAIL/{n++} END{print n+0}' $Q/toy.log)
( cd $C && python3 -m pytest -q -p no:cacheprovider tests ) > $Q/pytest.log 2>&1; p=$?
echo "toy rc=$t FAIL=$f pytest rc=$p $(tail -1 $Q/pytest.log)"
if [ $t -ne 0 ] || [ $f -ne 0 ] || [ $p -ne 0 ]; then echo "== tests failed: run not started"; touch $Q/FAILED; exit 1; fi
cd $Q || exit 1; echo "== start $(date '+%F %T') code $(git -C $C log -1 --format=%h) genome $G RAW $RAW"
THREADS=48 SPECIES_CODE=eri SPECIES_NAME="Erinaceus europaeus" PUBLISH=1 RAW_ALN_BASE=$RAW PIPELINE_COMMIT=$(git -C $C log -1 --format=%h) \
  /usr/bin/time -v -o $Q/run.time $C/SINEderella $G $Q/bank11.fa
rc=$?; echo "== SINEderella rc=$rc $(date '+%F %T')"
R=$(ls -dt $Q/run_* 2>/dev/null | head -1); echo "$R" > $Q/RUN
if [ $rc -eq 0 ] && [ -s $R/results/report.html ]; then touch $Q/DONE; else touch $Q/FAILED; fi
} >> $Q/pipeline.log 2>&1
