#!/usr/bin/env python3
"""Adds the rsi r5 consensus (r5_Rsi, Kramerov's file) and 20 random rsi r5_27seqs copies to the r1 alignment.
Reads view/p3_r1.aln.fa, fa/Consensus..., the rand100 plate; writes view/p3_r1_r5.aln.fa. Only whole r5 units, no flanks."""
import random,re
from step2 import plate,nw
from analyze import fa
from build_inputs import head_end
V={};o=[]
for l in open("view/p3_r1.aln.fa"):
    l=l.rstrip()
    if l[0]==">":o.append(l[1:]);V[l[1:]]=""
    else:V[o[-1]]+=l
H="r1_r3_P1_hla020_CONSENSUS_r1";hc=[i for i,c in enumerate(V[H]) if c!="-"]
r5={k:v.replace("-","") for k,v in fa("fa/Consensus_Rhin_Hla_and_Rsi_v1.aln.fa").items()}["r5_Rsi"]
e=head_end(r5);A,B,eq,n,g=nw(r5[:e],V[H].replace("-","")[:head_end(V[H].replace("-",""))])
print(len(r5),r5);print(A);print(B,eq,n,g)
N,S,C,cols=plate("rsi","r5_27seqs","rand100");u="".join(C[i] for i in cols);ce=head_end(u)
print("plate consensus head == r5_Rsi head:",u[:ce]==r5[:e],u[:ce])
# columns of the r5 head in the view; r5 bases opposite a hla gap are reported
m=[];h=0
for a,b in zip(A,B):
    if a!="-": m.append(hc[h] if b!="-" else None)
    if b!="-": h+=1
assert None not in m,"r5 head has bases that hla020 lacks"
random.seed(7);q=[x for x in N if sum(S[x][cols[k]]!="-" for k in range(ce))>=60];q=sorted(random.sample(q,20))
W=len(V[H]);rows={"r5_Rsi_CONSENSUS_first_unit":(["" if 0 else "-"]*W,{})}
for k,c in zip(m,r5[:e]):rows["r5_Rsi_CONSENSUS_first_unit"][0][k]=c
if len(u[:ce])==e:
    for x in q:
        r=["-"]*W;ins={}
        for k in range(ce):
            r[m[k]]=S[x][cols[k]].upper()
            if k<ce-1:
                z=re.sub("[-.]","",S[x][cols[k]+1:cols[k+1]]).upper()
                if z:ins[m[k]]=z
        rows["rsi_r5|"+x.split("|")[0]]=(r,ins)
mx={}
for r,i in rows.values():
    for k,z in i.items():mx[k]=max(mx.get(k,0),len(z))
def out(r,i):return "".join(c+i.get(k,"").ljust(mx.get(k,0),"-") for k,c in enumerate(r)).replace(".","-")
new={k:out(list(v),{}) for k,v in V.items()};new.update({k:out(*v) for k,v in rows.items()})
con=["r1_r3_P1_Rsi_CONSENSUS_r1","r5_Rsi_CONSENSUS_first_unit",H]
order=[o[0]]+con+[x for x in new if x.startswith("rsiP1|")]+[x for x in new if x.startswith("rsi_r5|")]+[x for x in new if x.startswith("hla020|")]
end=max(hc[:head_end(V[H].replace("-",""))])
end+=sum(v for k,v in mx.items() if k<=end)
keep=[i for i in range(end+1) if any(new[x][i]!="-" for x in order)]
with open("view/p3_r1_r5.aln.fa","w",newline="\n") as f:
    for x in order:
        s="".join(new[x][i] for i in keep);f.write(">%s\n%s\n"%(x,s));print("%-38s %s"%(x[:38],s))
def d(a,b):
    p=[(x,y) for x,y in zip(new[a],new[b])][:end+1];al=[z for z in p if "-" not in z];return sum(x==y for x,y in al),len(al),sum((x=="-")!=(y=="-") for x,y in p)
print("hla020 vs r1",d(H,con[0]),"hla020 vs r5",d(H,con[1]),"(identical, aligned, gap positions)")
# the r5 row also goes into the longer alignment itself (same columns, '-' after the first unit)
k5="r5_Rsi_CONSENSUS_first_unit"
with open("view/p3_r1_with_r5row.aln.fa","w",newline="\n") as f:
    for x in o:
        if x==k5: continue
        f.write(">%s\n%s\n"%(x,V[x]))
        if x==con[0]: f.write(">%s\n%s\n"%(k5,"".join(rows[k5][0])))
