"""rsi units (our consensuses, rsi.tsv) for the left and right stack with human tRNA-Ile; work/rsi_stacks.fa, tables/p1_rsi_stacks.tsv."""
import re
from step2 import nw
from analyze import fa
T=fa("work/lead_trna.fa");I=[k for k in T if "Ile-AAT-5-3" in k][0];ile=T[I]
rs={l.split("\t")[0]:l.rstrip().split("\t")[1].upper() for l in open("rsi.tsv")}
W=[("right_stack","single",n,0) for n in("r9_15seqs","r8_83seqs","r7_133seqs","r10_19seqs","r5_27seqs","r6_210seqs")]+[("right_stack","right",n,-1) for n in("r5_r5_P48","r5_r6_P26","r5_r3_P34","r1_r3_P1","r1_r2_r3_r3_C11")]+[("left_stack","left",n,0) for n in("r5_r5_P48","r5_r6_P26","r5_r3_P34","r1_r3_P1","r1_r3_P2","r1_r2_r3_r3_C11")]
o=open("work/rsi_stacks.fa","w",newline="\n");o.write(">%s\n%s\n"%(I,ile));t=open("tables/p1_rsi_stacks.tsv","w",newline="\n");t.write("stack\tunit\tconsensus\tidentical\taligned\tpct\tgap_nt\n")
for st,w,n,i in W:
    s=rs[n];P=[m.start() for m in re.finditer("TGGCTCAG|TAGCTCAG",s)]
    if n=="r1_r2_r3_r3_C11" and i==-1:pass
    a=max(0,P[i]-15);b=s[P[i]:].find("TGGGC",40);h=s[a:P[i]+82]
    _,_,e,l,g=nw(h,ile);o.write(">%s|%s_unit|%s\n%s\n"%(st,w,n,h));t.write("%s\t%s\t%s\t%d\t%d\t%.0f\t%d\n"%(st,w,n,e,l,100*e/l,g));print(st,w,n,P,e,l,"%.0f"%(100*e/l),g)
