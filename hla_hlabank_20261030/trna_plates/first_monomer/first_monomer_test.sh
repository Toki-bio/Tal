set -uo pipefail
source /home/toki/miniforge3/etc/profile.d/conda.sh; conda activate sinederella
mkdir -p /home/toki/rhin/rerun31_20261217/mono1 && cd /home/toki/rhin/rerun31_20261217/mono1 || exit 1
python3 - <<'PY'
import re
seq={};n=None
for l in open("../bank31_hla.fa"):
    l=l.strip()
    if l.startswith(">"): n=l[1:].split()[0]; seq[n]=""
    elif n: seq[n]+=l.upper()
out=open("queries.fa","w")
for k in ["consensus_10seqs_b","consensus_10seqs_noterm","consensus_12seqs","consensus_28seqs"]:
    s=seq[k]
    m=re.search(r"GTTAAGAG(.{12})(?=[CT]GCGAGC)",s)
    j=s.find("GGTTCGATTCCC")
    end=j+12+8 if j>0 else 95
    mono=s[:end]
    ins=m.group(1)
    del_=s[:m.start(1)]+s[m.end(1):end]
    print(k,"insertion",ins,"at",m.start(1)+1,"-",m.end(1),"monomer1 len",len(mono),"without",len(del_))
    out.write(">%s_m1_with\n%s\n>%s_m1_noins\n%s\n"%(k,mono,k,del_))
PY
esl-shuffle -d -N 50 --seed 42 queries.fa > shuf.fa
ssearch36 -3 -m 8 -E 10 queries.fa /home/toki/refs/smallrna/hg19-tRNAs.fa > ss.m8
ssearch36 -3 -m 8 -E 10 shuf.fa /home/toki/refs/smallrna/hg19-tRNAs.fa > shuf.m8
echo "== best hit per query (identity, aln len, q span, bits)"
for q in $(grep '>' queries.fa | tr -d '>'); do awk -v q=$q '$1==q' ss.m8 | sort -k12,12gr | head -2 | awk '{print $1,$2,$3,$4,$7"-"$8,$12}'; done
echo "== shuffle max bits"; awk '{if($12>m)m=$12}END{print m}' shuf.m8
echo "== best tRNA-Ile hit per query"
for q in $(grep '>' queries.fa | tr -d '>'); do awk -v q=$q '$1==q && $2 ~ /tRNA-Ile/' ss.m8 | sort -k12,12gr | head -1 | awk '{print $1,$2,$3,$4,$7"-"$8,$12}'; done
# alignments vs tRNA-Ile-GAT-1-2
grep -A1 'tRNA-Ile-GAT-1-2' /home/toki/refs/smallrna/hg19-tRNAs.fa | head -2 > ile.fa
for q in $(grep '>' queries.fa | tr -d '>'); do awk -v q=">$q" '$0==q{p=1;print;next}/^>/{p=0}p' queries.fa > q1.fa; ssearch36 -3 -n -d 1 -m 0 q1.fa ile.fa 2>/dev/null | awk '/^>>/{p=1}p' | head -14; done > align_text.txt
cat align_text.txt | head -80
