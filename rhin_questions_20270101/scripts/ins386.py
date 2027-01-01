#!/usr/bin/env python3
"""Is the 386 insertion a copy of the sequence to its left, and is it the insertion of consensus_12seqs? One gap allowed.
Reads work/cons9.aln.fa (same frame as step2.py). Writes tables/p2_gapped.tsv"""
import random,functools
from analyze import fa
C=fa("work/cons9.aln.fa")
@functools.lru_cache(None)
def aln(a,b):
    # match +1, mismatch -1, internal gap -2 per base, ends free; returns score,top,bottom
    n,m=len(a),len(b);S=[[0]*(m+1) for _ in range(n+1)];T=[[""]*(m+1) for _ in range(n+1)]
    for i in range(n+1):
        for j in range(m+1):
            if i==0 or j==0: T[i][j]="U" if i else "L" ;continue
            S[i][j],T[i][j]=max((S[i-1][j-1]+(1 if a[i-1]==b[j-1] else -1),"D"),(S[i-1][j]-(0 if j==m else 2),"U"),(S[i][j-1]-(0 if i==n else 2),"L"))
    i,j,A,B=n,m,"",""
    while i or j:
        t=T[i][j]
        if t=="D":i-=1;j-=1;A+=a[i];B+=b[j]
        elif t=="U":i-=1;A+=a[i];B+="-"
        else:j-=1;A+="-";B+=b[j]
    return S[n][m],A[::-1],B[::-1]
if __name__=="__main__":
    random.seed(1);N=20000;out=[];ins={}
    get=lambda s:(C[s+"_CONS"][19:31].replace("-",""),C[s+"_CONS"][31:43].replace("-",""))
    def test(name,i,p):
        ob,A,B=aln(p,i);k=sum(aln(p,"".join(random.sample(i,len(i))))[0]>=ob for _ in range(N))
        pr=[(x,y) for x,y in zip(A,B) if x!="-" and y!="-"]
        print(name,"\n ",A,"\n ",B,"score",ob,"identical %d/%d"%(sum(x==y for x,y in pr),len(pr)),"P(shuffled)=%.5f"%(k/N))
        out.append([name,A,B,ob,"%d/%d"%(sum(x==y for x,y in pr),len(pr)),"%.5f"%(k/N)])
    for s in["c12","c10b","c10nt","c28","c47","c386ins","c386"]:
        p,i=get(s);test(s+": left 12 nt vs insertion",i,p)
        c=C[s+"_CONS"];u=(c[:31]+c[43:]).replace("-","")
        w=sorted(((aln(u[k:k+12],i)[0],u[k:k+12],k+1) for k in range(len(u)-11)),reverse=True)[:4];print("   best places in the unit:",w)
    for s in["c386ins","c386"]:
        for q in["c12","c10b","c28"]: test("%s insertion vs %s insertion"%(s,q),get(s)[1],get(q)[1])
        test(s+" insertion vs left 12 nt of c12",get(s)[1],get("c12")[0])
    with open("tables/p2_gapped.tsv","w",newline="\n") as o:
        o.write("comparison\ttop\tbottom\tscore\tidentical\tshuffled_insertions_as_good\n")
        for r in out:o.write("\t".join(map(str,r))+"\n")
