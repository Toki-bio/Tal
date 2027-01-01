#!/usr/bin/env python3
"""Inputs of the six alignments (work/v_*.ref.fa + .add.fa) from the rand100 plates, SINE copies only (no [grey]); recount of the 12-nt insertion by length."""
import re
from step2 import plate,cnt,nw
from analyze import fa
from build_inputs import head_end,r1_end,even,SHORT
D={k:v.replace("-","") for k,v in fa("fa/Consensus_Rhin_Hla_and_Rsi_v1.aln.fa").items()}
rs={l.split("\t")[0]:l.rstrip().split("\t")[1] for l in open("rsi.tsv")}
ung=lambda x:re.sub("[-.]","",x).upper()
SH=dict(SHORT,r5_r6_short_hla="hla_r5r6short",r6_210seqs="rsi_r6")
def copies(sp,sf,endf,k,minfrac=.8,which="rand100",minid=0):
    n,s,c,cols=plate(sp,sf,which);u="".join(c[i] for i in cols);e=endf(u);a,b=cols[0],cols[e-1]
    ok=[(x,ung(s[x][a:b+1])) for x in n if "grey" not in x.lower()]
    full=[(x,y) for x,y in ok if cnt(s[x][cols[0]:cols[14]+1])>=12 and cnt(s[x][cols[e-15]:b+1])>=12]
    if minid: full=[(x,y) for x,y in full if (lambda r:r[3]>=60 and 100*r[2]/r[3]>=minid)(nw(y[:80],u[:76]))]   # drop copies whose left end is flank, not SINE
    print(sf,"SINE rows",len(ok),"complete in region",len(full));return [("%s|%s"%(SH[sf],x.replace(" ","_")),y) for x,y in even(full,k)],u[:e]
def w(name,ref,add):
    for t,r in(("ref",ref),("add",add)):
        with open("work/v_%s.%s.fa"%(name,t),"w",newline="\n") as o:
            for n,x in r:o.write(">%s\n%s\n"%(n,x))
H={sf:copies("hla",sf,head_end,20) for sf in["consensus_28seqs","consensus_47seqs","consensus_386seqs_ins","consensus_386seqs","consensus_12seqs","consensus_10seqs_b","consensus_10seqs_noterm","consensus_29seqs","r1_r3_P1_hla020"]}
cons=lambda sf:(sf+"_CONSENSUS",H[sf][1]); c=lambda sf,k=20:even(H[sf][0],k)
w("p1_cons47_cons28",[("@Ile-GAT-1-2",""),("@Ile-AAT-5-3",""),("@Lys-TTT-5-1",""),("@Ser-GCT-5-1","")]+[cons(x) for x in("consensus_29seqs","consensus_28seqs","consensus_47seqs")],c("consensus_28seqs")+c("consensus_47seqs"))
w("p1_cons386",[("@Ile-AAT-5-3",""),("@Pro-CGG-2-1",""),("@Pro-AGG-1-1","")]+[cons(x) for x in("consensus_29seqs","consensus_12seqs","consensus_386seqs_ins","consensus_386seqs")],c("consensus_386seqs_ins")+c("consensus_386seqs"))
U=fa("work/cons_units.fa");lr=[(k.replace("|","_")+"_unit",v) for side in("left","right","single") for k,v in U.items() if k.endswith("|"+side) and len(v)>=40]
w("p1_left_right_units",[("@Ile-AAT-5-3",""),("@Ile-GAT-1-2","")]+lr,[])
unit=lambda s:s[s.rfind("GATGGCTCAG")-11:]
full=lambda u:len(u)
w("p1_r5r6short_vs_r6",[("r5_r6_short_hla_CONSENSUS",D["r5_r6_short_hla"]),("r6_Rsi_CONSENSUS",D["r6_Rsi"]),("r3_unit_of_r5_r3_P34_rsi",unit(rs["r5_r3_P34"])),("right_unit_of_r5_r3_P34_hla",unit(D["r5_r3_P34_hla"]))],copies("hla","r5_r6_short_hla",full,15,which="rand100")[0]+copies("rsi","r6_210seqs",full,15)[0])
w("p2_insertion",[("@Ile-AAT-5-3","")]+[cons(x) for x in H],sum([c(x,18 if x.endswith("10seqs_b") else 8) for x in H],[]))
R,ru=copies("rsi","r1_r3_P1",r1_end,20,minid=65);h,hu=copies("hla","r1_r3_P1_hla020",r1_end,20,minid=65)
b=D["consensus_10seqs_b"];b29=D["consensus_29seqs"]
w("p3_r1",[("@Ile-AAT-5-3",""),("r1_r3_P1_Rsi_CONSENSUS_r1",ru),("r1_r3_P1_hla020_CONSENSUS_r1",hu),("consensus_10seqs_b_same_part",b[:b.find("CGCCCGGATGGCTCAG")])],R+h)
print("units vs r5_r6_short_hla / P34_hla right:")
for q in("r5_r6_short_hla","r5_r3_P34_hla"):
    a=D[q] if "short" in q else unit(D[q])
    for n,v in(("rsi r6_210seqs",rs["r6_210seqs"]),("rsi r6 of r5_r6_P26",unit(rs["r5_r6_P26"])),("rsi r3 of r5_r3_P34",unit(rs["r5_r3_P34"])),("rsi r3 of r1_r3_P1",unit(rs["r1_r3_P1"]))):
        _,_,e,l,g=nw(a,v);print(" %s vs %s: %d/%d %.1f%% gaps %d"%(q,n,e,l,100*e/l,g))
with open("tables/p2_recount.tsv","w",newline="\n") as o:
    o.write("subfamily\tplate\tcopies\twith_insertion\twithout\tunclear\n")
    for sf in list(H)+["r5_r6_short_hla"]:
        for k in("top100","rand100"):
            n,s,cc,cols=plate("hla",sf,k);u="".join(cc[i] for i in cols)
            m=re.search("GGTTA{1,2}GA[GA]",u);has=sf.startswith("consensus_") and "29" not in sf;L=(11 if "386" in sf else 12) if has else 0
            st=m.end()-9;en=m.end()+L+8;base=17;v=[0,0,0]
            for x in n:
                if cnt(s[x][cols[max(0,st-10)]:cols[st]])<7 or cnt(s[x][cols[en]:cols[en+10]])<7: continue
                q=cnt(s[x][cols[st]:cols[en-1]+1]);v[0 if q>=base+8 else 1 if q<=base+4 else 2]+=1
            o.write("%s\t%s\t%d\t%d\t%d\t%d\n"%(sf,k,sum(v),*v))
