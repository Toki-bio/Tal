"""The 43 nt of hla r5_r3_hla020 that rsi r1_r3_P1 lacks (50 nt against 7 between the flanks). All random copies of the Tal plates, cut from GATTCCCACATGGGCCAGTG to AGCAGCAAGGTTGCCGG.
Length between the two flanks is counted per copy; writes tables/p3_43nt_lengths.tsv and view/p3_43nt.aln.fa (25 random copies each, of those with whole flanks and no other long indel)."""
import re,random
from collections import Counter
from step2 import plate
U=lambda s:re.sub("[-.]","",s).upper()
def cut(sp,sf,left,right):
    n,s,c,cols=plate(sp,sf,"rand100");u="".join(c[i] for i in cols);a=u.index(left);b=a+len(left);d=u.index(right,b);e=d+len(right)
    f=lambda r:(r[cols[a]:cols[b-1]+1],r[cols[b-1]+1:cols[d]],r[cols[d]:cols[e-1]+1])
    R=[]
    for x in n:
        l,m,r=f(s[x])
        if len(U(l))>=len(left)*.7 and len(U(r))>=len(right)*.7:R.append((x,U(l),U(m),U(r)))
    return f(c),R
L="GATTCCCACATGGGCCAGTG";cr,rs=cut("rsi","r1_r3_P1",L,"AACCACAAGGTTGCC");ch,hl=cut("hla","r1_r3_P1_hla020",L,"AGCAGCAAGGTTGCC")
print("consensus middle rsi",U(cr[1]),len(U(cr[1])),"| hla",U(ch[1]),len(U(ch[1])))
with open("tables/p3_43nt_lengths.tsv","w",newline="\n") as o:
    o.write("consensus\tcopies\tmiddle_length_nt\tcopies_with_it\n")
    for k,R in(("rsi r1_r3_P1",rs),("hla r5_r3_hla020",hl)):
        c=Counter(len(x[2]) for x in R);print(k,len(R),sorted(c.items()))
        for z in sorted(c):o.write("%s\t%d\t%d\t%d\n"%(k,len(R),z,c[z]))
# view: simple pairwise placement onto the consensus columns with step2.nw
from step2 import nw
H=U(ch[1]);random.seed(3);rows=[("rsi_r1_r3_P1_CONSENSUS",U(cr[0]),U(cr[1]),U(cr[2])),("hla_r5_r3_hla020_CONSENSUS",U(ch[0]),H,U(ch[2]))]
def pick(R,lo,hi,p):
    q=[x for x in R if lo<=len(x[2])<=hi and len(x[1])==20 and len(x[3])==15 and sum(u==v for u,v in zip(x[1],L))>=14 and sum(u==v for u,v in zip(x[3],rows[1][3]))>=10]
    print(p,len(q),"of",len(R),"with both flanks whole and no other long indel");return[(p+"|"+x[0].split("|")[0],)+x[1:] for x in random.sample(q,min(25,len(q)))]
rows+=pick(rs,4,10,"rsi")+pick(hl,len(H)-5,len(H)+5,"hla")
def star(ref,seqs):
    n=len(ref);P=[]
    for s in seqs:
        A,B=nw(ref,s)[:2];b=["-"]*n;ins=[""]*(n+1);i=0
        for x,y in zip(A,B):
            if x=="-":ins[i]+=y
            else:b[i]=y;i+=1
        P.append((b,ins))
    I=[max(len(p[1][i]) for p in P) for i in range(n+1)]
    return["".join(p[1][i].ljust(I[i],"-")+(p[0][i] if i<n else "") for i in range(n+1)) for p in P]
l=[x[1] for x in rows];r=[x[3] for x in rows]
isr=[x[0].startswith("rsi") for x in rows];hm=iter(star(H,[x[2] for x,i in zip(rows,isr) if not i]))
m=[None if i else next(hm) for i in isr];w=len(next(x for x in m if x));hc=[k for k,z in enumerate(m[1]) if z!="-"]   # rsi bases stand under the last bases of the hla consensus
def put(z):
    q=["-"]*w
    for k,b in zip(hc[-len(z):],z):q[k]=b
    return "".join(q)
m=[put(x[2]) if i else y for x,i,y in zip(rows,isr,m)]
with open("view/p3_43nt.aln.fa","w",newline="\n") as o:
    for x,a,b,c in zip(rows,l,m,r):o.write(">%s\n%s\n"%(x[0],a+b+c));print("%-40s %s %s %s"%(x[0][:40],a,b,c))
