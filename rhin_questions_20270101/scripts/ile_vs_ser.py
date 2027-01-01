"""Ile or Ser for cons_47? Counted on the owner's own alignment (pasted 2027-01-01), plus ssearch scores of all unit heads."""
import re
from step2 import nw
from analyze import fa,hits
A={"IleGAT":"--------GGCCGGTTAGCTCAGTTGGTAA-GAGC-----------GTGGTGCTGATAACACCAAGGTCGCGGGCTCGACTCCCGCACCGGCCA",
"IleAAT":"--------GGCCGGTTAGCTCAGTTGGTTA-GAGC-----------GTGGTGCTAATAACGCCAAGGTCGCGGGTTCGATCCCCGTACGGGCCA",
"c28":"---GGGCCGGCCGAGTGGCTCAGTTGGTTAAGAGCTCGCTCAAGAGTGCGAGCTCTGAGCAACAGGGTCGCCGGTTCGATTCCCGGCCCGA---",
"c47":"---GGGCCGGCCGAGTGGCTCAGTTGGTTAAGAGCTCGCTCAAGAGTTTGAGCTCTGAGCAACAG------CGGTTCGATTCCCAGCCCGA---",
"Ser":"GACGAGGTGGCCGAGTGGTTAAGGCGATGGACTGCTAATCCA-----TTGTGCTCTGCACA-------CGTGGGTTCGAATCCCATCCTCGTCG"}
L=len(A["c47"]);assert all(len(v)==L for v in A.values()),{k:len(v) for k,v in A.items()}
reg=[("5' end",0,8),("before A box",8,13),("A box / D arm",13,35),("insertion",35,46),("middle",46,65),("6-nt region",65,71),("B box / T arm",71,84),("3' end",84,94)]
for q in("c47","c28"):
    print(q,"matches/aligned");
    for n,a,b in reg+[("TOTAL",0,L)]:
        r=[]
        for t in("IleAAT","IleGAT","Ser"):
            p=[(x,y) for x,y in zip(A[q][a:b],A[t][a:b]) if x!="-" and y!="-"];r.append("%s %d/%d"%(t,sum(x==y for x,y in p),len(p)))
        print("  %-15s"%n,"   ".join(r))
    for t in("IleAAT","IleGAT"):
        d=[i for i in range(L) if "-" not in(A[q][i],A[t][i],A["Ser"][i]) and A[t][i]!=A["Ser"][i]]
        print("  positions where %s and Ser differ: %d; %s = Ile %d, = Ser %d, neither %d"%(t,len(d),q,sum(A[q][i]==A[t][i] for i in d),sum(A[q][i]==A["Ser"][i] for i in d),sum(A[q][i] not in(A[t][i],A["Ser"][i]) for i in d)))
print("c28 vs c47 substitutions",[(i+1,a,b) for i,(a,b) in enumerate(zip(A["c28"],A["c47"])) if a!=b and "-" not in(a,b)])
h=hits("work/cons_units.vs_trna.m8")
print("unit: Ile bits | Ser bits | Lys bits")
for q in h:
    if "right" in q: continue
    print("  %-32s"%q,*[("%.1f %s %s%% q%s-%s"%(h[q][i][0],h[q][i][1],h[q][i][2],h[q][i][4],h[q][i][5]) if i in h[q] else "-") for i in("Ile","Ser","Lys")],sep=" | ")
print("c47 in the three searches:");
for f in("work/heads_all.vs_trna.m8",):
    H=hits(f);g=[q for q in H if q.startswith("c47|")]
    from collections import Counter
    import statistics as st
    print(" copies: median Ser %.1f Lys %.1f Ile %.1f"%tuple(st.median([H[q].get(i,(0,))[0] for q in g]) for i in("Ser","Lys","Ile")), "best within 3 bits of the second:",sum((lambda s:s[0]-s[1]<3)(sorted((v[0] for v in H[q].values()),reverse=True)) for q in g),"of",len(g))
