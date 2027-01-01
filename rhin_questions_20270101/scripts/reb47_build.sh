set -euo pipefail
cd /home/toki/rhin/kramerov_20270101 || exit 1
source /home/toki/miniforge3/etc/profile.d/conda.sh; conda activate sinederella
C=/home/toki/SINEderella_main_20261218/sine_consensus.sh; md5sum $C; wc -l reb47_*.fa
awk '/^#/||/getopts/||/Usage/||/OUT/' $C | awk 'NR<=45'
mkdir -p reb47; for r in a b c; do mkdir -p reb47/$r; done
cp reb47_build.fa reb47/a/in.fa; cp reb47_check.fa reb47/b/in.fa; cat reb47_build.fa reb47_check.fa > reb47/c/in.fa
for r in a b c; do (cd reb47/$r; bash $C in.fa > out.txt 2> err.txt; echo "$r exit $?") & done; wait
for r in a b c; do echo "== $r"; ls reb47/$r; tail -n 5 reb47/$r/out.txt | cut -c1-400; tail -n 4 reb47/$r/err.txt | cut -c1-300; done
