"""Summarises tables/sep2847_sites.tsv: site states by label, haplotypes, number of 47-type sites, linkage r2 between sites (labels ignored)."""
from collections import Counter
R=[l.rstrip().split("\t") for l in open("tables/sep2847_sites.tsv")]
S=["45 G>T","46 C>T","6nt lost","82 G>A","96 T>A","118 G>A"]
def rep(R,t):
    print("\n##",t,len(R))
    for lab in("28","47"):
        q=[r for r in R if r[1]==lab]; 
        if not q: continue
        print(lab,len(q),"background mismatch %.1f%%"%(100*sum(int(r[4]) for r in q)/sum(int(r[3]) for r in q)),
          *("%s: 47-state %.0f%% (28 %.0f%%, other %.0f%%)"%(S[i],*(100*sum(r[2][i] in z for r in q)/len(q) for z in("1","0","x-?"))) for i in range(6)),sep="\n   ")
    F=[r for r in R if set(r[2])<=set("01")];print("clear at all 6:",len(F))
    n=Counter((r[2].count("1"),r[1]) for r in F)
    print("sites of 47 type 0..6:",[(k,n[k,"28"],n[k,"47"]) for k in range(7)])
    h=Counter(r[2] for r in F);l=Counter((r[2],r[1]) for r in F)
    for a,c in h.most_common(16):print("  ",a,c,"%.1f%%"%(100*c/len(F)),"28:",l[a,"28"],"47:",l[a,"47"])
    print("r2 (D' sign)")
    for i in range(6):
        o=[]
        for j in range(6):
            p=[(int(r[2][i]),int(r[2][j])) for r in R if r[2][i] in"01" and r[2][j] in"01"];N=len(p)
            a=sum(x for x,_ in p)/N;b=sum(y for _,y in p)/N;ab=sum(x*y for x,y in p)/N
            o.append("%5.2f"%((ab-a*b)**2/(a*(1-a)*b*(1-b))))
        print("  ",S[i].ljust(9),*o)
rep(R,"all firm copies")
rep([r for r in R if int(r[3])>=110 and int(r[4])<=3],"young: at most 3 mismatches outside the sites")
