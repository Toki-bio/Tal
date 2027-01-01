"""Is the left unit of a copy closer to the rsi r1 head or the rsi r5 head? Control: rsi copies of r1_r3_P1 (expect r1) and r5_27seqs (expect r5)."""
import re
from concurrent.futures import ProcessPoolExecutor
from step2 import plate,nw
from analyze import fa
from build_inputs import head_end
D={k:v.replace("-","") for k,v in fa("fa/Consensus_Rhin_Hla_and_Rsi_v1.aln.fa").items()}
hd=lambda s:s[:head_end(s)]
R1,R5=hd(D["r1_r3_P1_Rsi"]),hd(D["r5_Rsi"])
pc=lambda a,b:(lambda r:100*r[2]/r[3])(nw(a,b))
S=[("rsi","r1_r3_P1"),("rsi","r5_27seqs"),("hla","r1_r3_P1_hla020"),("hla","consensus_29seqs"),("hla","consensus_10seqs_noterm"),("hla","consensus_12seqs"),("hla","r5_r5_P48_hla007"),("hla","r5_r6_long_hla"),("hla","r5_27seqs_hla")]
def one(a):
    sp,sf=a;n,s,c,cols=plate(sp,sf,"rand100");u="".join(c[i] for i in cols);e=head_end(u);v=[0,0,0]
    for x in n:
        y=re.sub("[-.]","",s[x][cols[0]:cols[e-1]+1]).upper()
        if len(y)<60: continue
        p,q=nw(y,R1),nw(y,R5);d=(p[2]-p[4])-(q[2]-q[4]);v[0 if d>0 else 1 if d<0 else 2]+=1
    return "%s %s\t%.1f\t%.1f\t%d\t%d\t%d\t%d"%(sp,sf,pc(u[:e],R1),pc(u[:e],R5),sum(v),*v)
if __name__=="__main__":
    print("r1_Rsi head vs r5_Rsi head %.1f"%pc(R1,R5))
    with ProcessPoolExecutor(8) as ex: L=list(ex.map(one,S))
    open("tables/p3_r1_or_r5.tsv","w",newline="\n").write("left unit of\tconsensus_vs_rsi_r1_pct\tconsensus_vs_rsi_r5_pct\tcopies\tcloser_to_r1\tcloser_to_r5\ttie\n"+"\n".join(L)+"\n")
    for t in("tRNA-Ile-AAT-5-3","tRNA-Ile-GAT-1-2"):
        q=fa("work/trna4.fa")["Homo_sapiens_"+t];print(t,"r1 %.1f r5 %.1f"%(pc(R1,q),pc(R5,q)))
