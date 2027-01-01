"""Pairwise alignments (gap cost 'length' of trna_global.py is -12 -3; here step2.nw) of both 386 heads with the leading tRNA of each isotype; prints them and counts."""
from step2 import nw
from analyze import fa
C=fa("work/heads5.fa");T=fa("work/lead_trna.fa")
print("head\ttRNA\tidentical\taligned\tpct\tgaps\tgap_nt")
import re
for h in("c386ins","c386"):
    R=[]
    for t,q in T.items():
        A,B,e,l,g=nw(C[h].replace("-",""),q);k=[i for i,(a,b) in enumerate(zip(A,B)) if a!="-" and b!="-"];a,b=A[k[0]:k[-1]+1],B[k[0]:k[-1]+1]
        R.append((e,l,len(re.findall("-+",a))+len(re.findall("-+",b)),a.count("-")+b.count("-"),t,A,B))
    for r in sorted(R,key=lambda r:-r[0]):print(h,r[4],r[0],r[1],"%.0f"%(100*r[0]/r[1]),r[2],r[3],sep="\t")
    for r in sorted(R,key=lambda r:-r[0]):
        if re.search("Ile-AAT-1-1|Pro-AGG|Arg",r[4]):print("#",r[4]);print("#",r[5]);print("#","".join("|" if a==b else " " for a,b in zip(r[5],r[6])));print("#",r[6])
