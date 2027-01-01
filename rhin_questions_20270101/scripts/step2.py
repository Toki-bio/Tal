#!/usr/bin/env python3
"""Second step. Writes work/repair.fa (heads with the indels undone), tables/p2_plates.tsv, p3_plates.tsv, p3_middle.tsv, p1_r6.tsv, p1_heads_identity.tsv"""
import re,random
from build_inputs import read_aln,TAL
from analyze import fa
def plate(sp,sf,k):
    if sp=="hla" and sf=="r5_r6_short_hla": sf="r6_hla"   # renamed in Tal 2027-01-01
    if sp=="hla" and sf=="r1_r3_P1_hla020": sf="r5_r3_hla020"   # same
    d="hla_mono_20261218" if sp=="hla" else "rsi_final_20261102"
    n,s=read_aln("%s/%s/alignments/%s_%s_%s.aln.fa"%(TAL,d,sp,sf,k)); c=s[sf].upper()
    return [x for x in n if x not in(sf,sf+"_extended")],s,c,[i for i,ch in enumerate(c) if ch not in "-."]
cnt=lambda x:len(re.sub("[-.]","",x))
def nw(a,b,m=5,x=-4,go=-12,ge=-3):
    N=float("-inf");n,l=len(a),len(b)
    M=[[N]*(l+1) for _ in range(n+1)];X=[r[:] for r in M];Y=[r[:] for r in M];M[0][0]=0
    for i in range(n+1):
        for j in range(l+1):
            if i and j: M[i][j]=max(M[i-1][j-1],X[i-1][j-1],Y[i-1][j-1])+(m if a[i-1]==b[j-1] else x)
            # free end gaps
            if i: X[i][j]=max(M[i-1][j]+(0 if j in(0,l) else go),X[i-1][j]+(0 if j in(0,l) else ge),Y[i-1][j]+(0 if j in(0,l) else go))
            if j: Y[i][j]=max(M[i][j-1]+(0 if i in(0,n) else go),Y[i][j-1]+(0 if i in(0,n) else ge),X[i][j-1]+(0 if i in(0,n) else go))
    i,j=n,l;st=max((M[i][j],"M"),(X[i][j],"X"),(Y[i][j],"Y"))[1];A=B=""
    while i or j:
        v={"M":M,"X":X,"Y":Y}[st][i][j]
        if st=="M":
            A+=a[i-1];B+=b[j-1];p=v-(m if a[i-1]==b[j-1] else x);i-=1;j-=1
            st=[t for t,T in(("M",M),("X",X),("Y",Y)) if T[i][j]==p][0]
        elif st=="X":
            A+=a[i-1];B+="-";e=j in(0,l);i-=1
            st=[t for t,T,g in(("M",M,go),("X",X,ge),("Y",Y,go)) if T[i][j]+(0 if e else g)==v][0]
        else:
            A+="-";B+=b[j-1];e=i in(0,n);j-=1
            st=[t for t,T,g in(("M",M,go),("Y",Y,ge),("X",X,go)) if T[i][j]+(0 if e else g)==v][0]
    A,B=A[::-1],B[::-1];p=[(u,w) for u,w in zip(A,B) if u!="-" and w!="-"]
    eq=sum(u==w for u,w in p);f=[k for k,(u,w) in enumerate(zip(A,B)) if u!="-" and w!="-"]
    if not f: return A,B,0,1,0
    ig=sum((u=="-")!=(w=="-") for u,w in zip(A[f[0]:f[-1]+1],B[f[0]:f[-1]+1]))
    return A,B,eq,len(p),ig
if __name__=="__main__":
    C=fa("work/cons9.aln.fa");T=fa("work/trna4.fa");D={k:v.replace("-","") for k,v in fa("fa/Consensus_Rhin_Hla_and_Rsi_v1.aln.fa").items()}
    with open("work/repair.fa","w",newline="\n") as o:
        for s in ["c28","c47","c12","c10b","c10nt","c386ins","c386"]:
            c=C[s+"_CONS"];noi=c[:31]+c[43:]
            o.write(">%s|asis\n%s\n>%s|insertion_removed\n%s\n"%(s,c.replace("-",""),s,noi.replace("-","")))
            if s=="c47":
                g=c[:62]+"GGTCGC"+c[68:]; assert c[62:68]=="------"
                o.write(">c47|6nt_restored\n%s\n>c47|insertion_removed_6nt_restored\n%s\n"%(g,(g[:31]+g[43:]).replace("-","")))
            if s=="c386":
                g=c[:52]+C["c386ins_CONS"][52:63]+c[63:]
                o.write(">c386|insertion_removed_11nt_restored\n%s\n"%(g[:31]+g[43:]).replace("-",""))
    with open("tables/p1_heads_identity.tsv","w",newline="\n") as o:
        o.write("head\tagainst\tidentical\taligned\tpct\tinternal_gaps\n")
        for s in ["c28","c47","c386ins","c386","c29"]:
            a=C[s+"_CONS"].replace("-","")
            for n,t in list(T.items())+[("c29 head",C["c29_CONS"].replace("-",""))]:
                _,_,e,l,g=nw(a,t); o.write("%s\t%s\t%d\t%d\t%.1f\t%d\n"%(s,n.replace("Homo_sapiens_",""),e,l,100*e/l,g))
    with open("tables/p2_plates.tsv","w",newline="\n") as o:
        o.write("subfamily\tplate\tcopies_covering\tcarry_insertion\tlack_insertion\tpartial\n")
        for sf in ["consensus_10seqs_b","consensus_10seqs_noterm","consensus_12seqs","consensus_28seqs","consensus_47seqs","consensus_386seqs","consensus_386seqs_ins","consensus_29seqs","r1_r3_P1_hla020","r5_r6_short_hla"]:
            for k in ["top100","rand100"]:
                n,s,c,cols=plate("hla",sf,k);u="".join(c[i] for i in cols);p=re.search("GGTTA{1,2}GAG|GGTTAAGAA",u).end()
                has=sf.startswith("consensus_") and "29" not in sf
                L=11 if "386" in sf else 12
                a,b=(cols[p-1]+1,cols[p+L]) if has else (cols[p-1]+1,cols[p])
                v=[0,0,0]
                for x in n:
                    if cnt(s[x][cols[p-16]:cols[p-1]+1])<8 or cnt(s[x][b:cols[p+(L if has else 0)+15]])<8: continue
                    q=cnt(s[x][a:b]);v[0 if q>=8 else 1 if q<=3 else 2]+=1
                o.write("%s\t%s\t%d\t%d\t%d\t%d\n"%(sf,k,sum(v),*v))
    R=D["r1_r3_P1_Rsi"];H=D["r1_r3_P1_hla020"]
    rj=R.find("GGGCCAGTGGGCTCTCAACC")+9   # last base shared with the head part
    hs=H.find("GGGCCAGTGAGCTGCGCC")+9;he=H.find("GCTCTTAGCAGCAAGG")
    print("rsi junction",R[rj-12:rj],"|",R[rj:rj+15]); print("hla block",hs+1,he,H[hs:he],he-hs)
    with open("tables/p3_plates.tsv","w",newline="\n") as o:
        o.write("subfamily\tplate\tcopies_covering\tblock_present\tblock_absent\tpartial\n")
        for sp,sf in(("rsi","r1_r3_P1"),("hla","r1_r3_P1_hla020")):
            for k in["top100","rand100"]:
                n,s,c,cols=plate(sp,sf,k);v=[0,0,0]
                if sp=="rsi": a,b,l,r=cols[rj-1]+1,cols[rj],rj,rj
                else: a,b,l,r=cols[hs],cols[he],hs,he
                for x in n:
                    if cnt(s[x][cols[l-20]:cols[l-1]+1])<10 or cnt(s[x][cols[r]:cols[r+20]])<10: continue
                    q=cnt(s[x][a:b]);v[0 if q>=30 else 1 if q<=10 else 2]+=1
                o.write("%s %s\t%s\t%d\t%d\t%d\t%d\n"%(sp,sf,k,sum(v),*v))
    def mid(s,st): 
        i=s.find(st);j=s.find("TTGAACACGGCACC",i);return s[i:j]
    rm=mid(R,"GCTCTCAACCACAAGG");hm=mid(H,"GCTCTTAGCAGCAAGG")
    rr=R[R.rfind("CTCTCAACCACAAGG")-1:][:70];hr=H[H.rfind("CAACAAGGTTGCCGG"):][:70]
    B=D["consensus_10seqs_b"];bm=mid(B,"GCTCCTAACAACAAGG");E=D["consensus_29seqs"];er=E[E.find("GCTCCTAACAACAAGG"):][:70]
    with open("tables/p3_middle.tsv","w",newline="\n") as o:
        o.write("comparison\tidentical\taligned\tpct\tinternal_gaps\n")
        for nme,a,b in(("rsi r1 centre vs rsi own r3 unit",rm,rr),("rsi r1 centre vs hla020 r1 centre",rm,hm),("rsi r1 centre vs hla cons_10seqs_b centre",rm,bm),("hla020 r1 centre vs hla020 own r3 unit",hm,hr),("hla020 r1 centre vs hla cons_10seqs_b centre",hm,bm),("rsi r1 head vs hla020 r1 head",R[:rj],H[:hs])):
            A,Bb,e,l,g=nw(a,b);o.write("%s\t%d\t%d\t%.1f\t%d\n"%(nme,e,l,100*e/l,g));print(nme);print(A);print(Bb)
    rs={l.split("\t")[0]:l.rstrip().split("\t")[1] for l in open("rsi.tsv")}
    q=D["r5_r6_short_hla"]
    P=D["r5_r3_P34_hla"];P=P[P.rfind("GGGCGGCCGGATGG"):]
    R3=rs["r5_r3_P34"];R3=R3[R3.rfind("GATGGCTCAG")-11:] 
    cand={"r6_Rsi":D["r6_Rsi"],"r6_210seqs (rsi)":rs["r6_210seqs"],"r5_r6_long_hla, right unit":D["r5_r6_long_hla"][D["r5_r6_long_hla"].rfind("GGGCGGCCGGATGG"):],"r5_r3_P34_hla, right unit (r3)":P,"r5_r3_P34 rsi, right unit (r3)":R3,"r5_Rsi":D["r5_Rsi"],"r5_27seqs_hla":D["r5_27seqs_hla"],"r8_hla":D["r8_hla"]}
    with open("tables/p1_r6.tsv","w",newline="\n") as o:
        o.write("r5_r6_short_hla against\tidentical\taligned\tpct\tinternal_gaps\tlength\n")
        for k,(e,l,g,z) in sorted(((k,nw(q,v)[2:]+(len(v),)) for k,v in cand.items()),key=lambda x:-x[1][0]/x[1][1]): o.write("%s\t%d\t%d\t%.1f\t%d\t%d\n"%(k,e,l,100*e/l,g,z))
    # chance for the duplication: shuffled insertions, best = match to the window right before it
    random.seed(1)
    with open("tables/p2_chance.tsv","w",newline="\n") as o:
        o.write("consensus\tmatch_to_preceding_12\tchance_of_this_match_or_better_(shuffled_insertion)\n")
        for s in["c12","c10b","c10nt","c28","c47","c386ins","c386"]:
            c=C[s+"_CONS"];i,p=c[31:43],c[19:31];f=lambda z:sum(a==b for a,b in zip(z,p));ob=f(i);k=0
            for _ in range(100000):
                z=list(i);random.shuffle(z);k+=f(z)>=ob
            o.write("%s\t%d/%d\t%.4f\n"%(s,ob,12-i.count("-"),k/100000))
