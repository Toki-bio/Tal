"""Heads of 386_ins and 386: every human tRNA aligned to the head on its own (same scores as trna_global.py), with the alignment kept.
Checks the scores against tables/p1_trna_global.tsv, sweeps the gap cost (tables/p1_386_gapcost.tsv), writes view/p1_<head>_pairs.aln.fa: head on top, each tRNA in its own best alignment."""
import csv,multiprocessing as mp
from trna_global import fa,nw
H={k:v for k,v in {k.split("|")[0]:v for k,v in fa("view/p1_386_trnas.aln.fa").items()}.items() if "386" in k}
HC={k:v for k,v in {k.split("|")[0]:v for k,v in fa("view/p1_386_trnas.aln.fa").items()}.items() if "28seqs" in k or "29seqs" in k}
H={"c386ins":H["consensus_386seqs_ins_head"],"c386":H["consensus_386seqs_head"],"c28":HC["consensus_28seqs_head"],"c29":HC["consensus_29seqs_head"]}
T={};seen=set()
for t,q in fa("work/hg19-tRNAs.fa").items():
    if q not in seen and len(q)<=95:seen.add(q);T[t.split("tRNA-")[1]]=q
def tb(a,b,go,ge):
    N=-10**6;n,l=len(a),len(b);S={}
    for i in range(n+1):
        for j in range(l+1):
            if i and j:
                p,w=max((S[i-1,j-1,c][0],c) for c in "MXY");S[i,j,"M"]=(p+(5 if a[i-1]==b[j-1] else -4),w)
            else:S[i,j,"M"]=(0 if i==j==0 else N,None)
            e=j in(0,l);S[i,j,"X"]=max((S[i-1,j,c][0]+(0 if e else ge if c=="X" else go),c) for c in "MXY") if i else (N,None)
            e=i in(0,n);S[i,j,"Y"]=max((S[i,j-1,c][0]+(0 if e else ge if c=="Y" else go),c) for c in "MXY") if j else (N,None)
    s,c=max((S[n,l,c][0],c) for c in "MXY");i,j=n,l;A=B=""
    while i or j:
        w=S[i,j,c][1]
        if c=="M":i-=1;j-=1;A+=a[i];B+=b[j]
        elif c=="X":i-=1;A+=a[i];B+="-"
        else:j-=1;A+="-";B+=b[j]
        c=w
    return s,A[::-1],B[::-1]
def stat(A,B):
    k=[i for i in range(len(A)) if A[i]!="-" and B[i]!="-"];lo,hi=k[0],k[-1];g=ev=0;p=""
    for i in range(lo,hi+1):
        c="a" if A[i]=="-" else "b" if B[i]=="-" else ""
        if c:g+=1;ev+=c!=p
        p=c
    return sum(A[i]==B[i] for i in k),len(k),ev,g
def job(r):
    h,go,ge=r;b={}
    for t,q in T.items():
        x=nw(H[h],q,go,ge)[0];i=t.split("-")[0]
        if i not in b or x>b[i][0]:b[i]=(x,t)
    return r,sorted(b.items(),key=lambda z:-z[1][0])
if __name__=="__main__":
    print(len(T),"different tRNAs",{k:len(v) for k,v in H.items()})
    SW=[(-5,0),(-10,0),(-15,0),(-20,0),(-25,0),(-5,-2),(-8,-2),(-12,-2),(-12,-3),(-16,-4),(-20,-5)]
    with mp.Pool(8) as P:R=dict(P.map(job,[(h,*g) for h in H for g in SW],1))
    with open("tables/p1_386_gapcost.tsv","w",newline="\n") as o:
        o.write("head\tfirst_gap_base\tnext_gap_base\tfirst\tscore\tsecond\tscore\tIle_rank\tIle_gene\tIle_score\n")
        for (h,go,ge),L in R.items():
            k=[x[0] for x in L].index("Ile");z="\t".join(map(str,[h,go,ge,L[0][1][1],L[0][1][0],L[1][1][1],L[1][1][0],k+1,L[k][1][1],L[k][1][0]]));o.write(z+"\n");print(z)
    G={(r["head"],r["gap_cost"],r["rank"]):(r["gene"],int(r["score"])) for r in csv.DictReader(open("tables/p1_trna_global.tsv"),delimiter="\t")}
    for h in("c386ins","c386"):
        rows=[]
        for nm,go,ge in(("event",-15,0),("length",-12,-3)):
            L=R[h,go,ge];assert G[h,nm,"1"]==(L[0][1][1],L[0][1][0]),(h,nm,L[0])
            for rk,(iso,(s,t)) in enumerate(L,1):
                if rk==1 or iso=="Ile":
                    s2,A,B=tb(H[h],T[t],go,ge);assert s2==s,(s2,s);e,q,ev,g=stat(A,B)
                    print("\n",h,nm,"rank",rk,t,"score",s,"= 5x%d - 4x%d - gaps %d"%(e,q-e,5*e-4*(q-e)-s),"identical",e,"/",q,"gap events",ev,"nt",g)
                    print("  ",A);print("  ","".join("|" if x==y and x!="-" else " " for x,y in zip(A,B)));print("  ",B)
                    rows.append(("%d_tRNA-%s_score_%d_%s"%(rk,t,s,"gap_as_one_event" if nm=="event" else "gap_by_length"),A,B))
        n=len(H[h]);I=[0]*(n+1);P=[]
        for nm,A,B in rows:
            base=["-"]*n;ins=[""]*(n+1);i=0
            for x,y in zip(A,B):
                if x=="-":ins[i]+=y
                else:base[i]=y;i+=1
            P.append((nm,base,ins));I=[max(u,len(v)) for u,v in zip(I,ins)]
        f=lambda b,s:"".join((s[i].rjust(I[i],"-") if i==0 else s[i].ljust(I[i],"-"))+(b[i] if i<n else "") for i in range(n+1))
        with open("view/p1_%s_pairs.aln.fa"%h,"w",newline="\n") as o:
            o.write(">%s_first_unit\n%s\n"%({"c386ins":"consensus_386seqs_ins","c386":"consensus_386seqs"}[h],f(list(H[h]),[""]*(n+1))))
            for nm,b,s in P:o.write(">%s\n%s\n"%(nm,f(b,s)))
