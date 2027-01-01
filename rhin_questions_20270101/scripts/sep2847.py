"""Are consensus_28seqs and consensus_47seqs separate? Reads all firm copies of both (assigned fasta), aligns each to both consensuses' frame
(global, free ends, against cons_28), reads the state at 6 sites that differ, writes sep2847_sites.tsv (one row per copy)."""
import sys,re,multiprocessing as mp
C28="GGGCCGGCCGAGTGGCTCAGTTGGTTAAGAGCTCGCTCAAGAGTGCGAGCTCTGAGCAACAGGGTCGCCGGTTCGATTCCCGGCCCGAGCTGAGCTGCCGCTGAGCTGCCAACAGGTGGCAGGATGGCTCAGCT"
C47="GGGCCGGCCGAGTGGCTCAGTTGGTTAAGAGCTCGCTCAAGAGTTTGAGCTCTGAGCAACAGCGGTTCGATTCCCAGCCCGAGCTGAGCAGCCGCTGAGCTGCCAACAGGTAGCAGGATGGCTCAGCT"
def nw(a,b,m=5,x=-4,go=-15,ge=-3):
    N=-10**6;n,l=len(a),len(b);M=[[N]*(l+1) for _ in range(n+1)];X=[r[:] for r in M];Y=[r[:] for r in M]
    for i in range(n+1):X[i][0]=0
    for j in range(l+1):Y[0][j]=0
    M[0][0]=0
    for i in range(1,n+1):
        ai=a[i-1];Mp,Xp,Yp,Mi,Xi,Yi=M[i-1],X[i-1],Y[i-1],M[i],X[i],Y[i]
        for j in range(1,l+1):
            Mi[j]=max(Mp[j-1],Xp[j-1],Yp[j-1])+(m if ai==b[j-1] else x)
            e=j==l;Xi[j]=max(Mp[j]+(0 if e else go),Xp[j]+(0 if e else ge),Yp[j]+(0 if e else go))
            e=i==n;Yi[j]=max(Mi[j-1]+(0 if e else go),Yi[j-1]+(0 if e else ge),Xi[j-1]+(0 if e else go))
    i,j=n,l;st=max((M[i][j],"M"),(X[i][j],"X"),(Y[i][j],"Y"))[1];mp_={}   # ref index j -> copy index i
    while i>0 and j>0:
        if st=="M":
            mp_[j]=i;i-=1;j-=1;st=max((M[i][j],"M"),(X[i][j],"X"),(Y[i][j],"Y"))[1]
        elif st=="X":
            g=0 if j==l else go;h=0 if j==l else ge;v=X[i][j];i-=1;st="M" if M[i][j]+g==v else "X" if X[i][j]+h==v else "Y"
        else:
            g=0 if i==n else go;h=0 if i==n else ge;v=Y[i][j];j-=1;st="M" if M[i][j]+g==v else "Y" if Y[i][j]+h==v else "X"
    return mp_
# 1-based in C28: substitutions (pos, 28 base, 47 base); indel = 6 nt
SUB=[(45,"G","T"),(46,"C","T"),(82,"G","A"),(96,"T","A"),(118,"G","A")]
def one(r):
    h,s,lab=r
    if len(s)<100 or len(s)>220: return None
    p=nw(s,C28);st=[]
    for q,u,v in SUB:
        b=s[p[q]-1] if q in p else "-";st.append("0" if b==u else "1" if b==v else "-" if b=="-" else "x")
    L=[k for k in range(50,60) if k in p];R=[k for k in range(74,82) if k in p]
    d="?"
    if L and R:
        a,b=L[-1],R[0];k=(p[b]-p[a])-(b-a);d="0" if abs(k)<=1 else "1" if -7<=k<=-5 else "x"
    st.insert(2,d)
    dq={q for q,_,_ in SUB};core=[q for q in range(1,135) if q not in dq and not 60<=q<=70]
    al=[q for q in core if q in p];mm=sum(s[p[q]-1]!=C28[q-1] for q in al)
    return "\t".join((h,lab,"".join(st),str(len(al)),str(mm)))
def rd(f,lab):
    h=None
    for l in open(f):
        if l[0]==">":
            if h:yield h,s,lab
            h=l[1:].split()[0];s=""
        else:s+=l.strip().upper()
    if h:yield h,s,lab
if __name__=="__main__":
    for q,u,v in SUB: assert C28[q-1]==u,(q,C28[q-1])
    print("controls:",one(("c28",C28,"28")),one(("c47",C47,"47")),file=sys.stderr)
    if len(sys.argv)<2: sys.exit()
    rec=[r for f,l in zip(sys.argv[1::2],sys.argv[2::2]) for r in rd(f,l)];print(len(rec),"copies",file=sys.stderr)
    with mp.Pool(40) as P, open("sep2847_sites.tsv","w") as o:
        n=0
        for x in P.imap(one,rec,100):
            if x:o.write(x+"\n");n+=1
    print(n,"written",file=sys.stderr)
