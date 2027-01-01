"""Whole head against all human tRNA genes, global with free ends. Gap costs: 'event' = a gap costs the same whatever its length (an indel is one event), 'length' = opening + 3 per nt (close to ssearch36).
Args: heads.fa shuffled.fa tRNAs.fa. Score match 5, mismatch -4."""
import sys,multiprocessing as mp
def fa(f):
    d={};h=None
    for l in open(f):
        if l[0]==">":h=l[1:].split()[0];d[h]=""
        else:d[h]+=l.strip().upper().replace("U","T").replace("-","")
    return d
def nw(a,b,go,ge):
    N=-10**6;n,l=len(a),len(b)
    # each cell: (score, identical, aligned)
    Z=(N,0,0);pM=[Z]*(l+1);pX=[Z]*(l+1);pY=[(0,0,0)]*(l+1);pM[0]=(0,0,0)
    for i in range(1,n+1):
        M=[Z]*(l+1);X=[Z]*(l+1);Y=[Z]*(l+1);X[0]=(0,0,0)
        for j in range(1,l+1):
            s,e,q=max(pM[j-1],pX[j-1],pY[j-1]);m=a[i-1]==b[j-1];M[j]=(s+(5 if m else -4),e+m,q+1)
            z=j==l;o,x=(0,0) if z else (go,ge)
            u,v,w=pM[j],pX[j],pY[j];X[j]=max((u[0]+o,u[1],u[2]),(v[0]+x,v[1],v[2]),(w[0]+o,w[1],w[2]))
            z=i==n;o,x=(0,0) if z else (go,ge)
            u,v,w=M[j-1],Y[j-1],X[j-1];Y[j]=max((u[0]+o,u[1],u[2]),(v[0]+x,v[1],v[2]),(w[0]+o,w[1],w[2]))
        pM,pX,pY=M,X,Y
    return max(pM[l],pX[l],pY[l])
T={}
def job(r):
    k,s=r;o=[]
    for nm,go,ge in(("event",-15,0),("length",-12,-3)):
        b={}
        for t,q in T.items():
            x=nw(s,q,go,ge);iso=t.split("tRNA-")[1].split("-")[0]
            if iso not in b or x>b[iso][0]:b[iso]=(x,t.split("tRNA-")[1])
        o.append((nm,sorted(b.items(),key=lambda z:-z[1][0][0])))
    return k,o
if __name__=="__main__":
    H,Q=fa(sys.argv[1]),fa(sys.argv[2]);seen=set()
    for t,q in fa(sys.argv[3]).items():
        if q not in seen and len(q)<=95:seen.add(q);T[t]=q
    print(len(T),"different tRNA sequences",file=sys.stderr)
    with mp.Pool(60) as P:R=dict(P.imap_unordered(job,list(H.items())+list(Q.items()),2))
    print("head\tgap_cost\trank\tisotype\tgene\tscore\tidentical\taligned\tpct\tshuffles_with_this_isotype_scoring_as_high\tshuffles_where_any_tRNA_scores_as_high\tshuffles_where_this_isotype_is_best\tn_shuffles")
    for h in H:
        nul=[R[k] for k in Q if k.rsplit("-shuffled",1)[0]==h]
        for g in(0,1):
            nm,L=R[h][g];D=[dict(x[g][1]) for x in nul]
            for r,(iso,((s,e,q),t)) in enumerate(L,1):
                if r<=4 or iso in("Ile","Pro","Ser","Lys"):
                    print(h,nm,r,iso,t,s,e,q,"%.0f"%(100*e/q),sum(d[iso][0][0]>=s for d in D),sum(x[g][1][0][1][0][0]>=s for x in nul),sum(x[g][1][0][0]==iso for x in nul),len(nul),sep="\t")
