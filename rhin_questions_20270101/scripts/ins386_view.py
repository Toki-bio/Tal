#!/usr/bin/env python3
"""Two small alignments for the 386 insertion, cut from view/p2_insertion.aln.fa, and the insertion read in all random copies of the Tal plates.
Writes view/p2_386_vs_12.aln.fa, view/p2_repeat_halves.aln.fa, tables/p2_insertion_letters.tsv"""
import re
from collections import Counter
from step2 import plate
n,s=[],{}
for l in open("view/p2_insertion.aln.fa"):
    l=l.rstrip()
    if l[0]==">": n.append(l[1:]);s[l[1:]]=""
    else: s[n[-1]]+=l
fam=lambda x:{"consensus_12seqs_CONSENSUS":"c12","consensus_386seqs_ins_CONSENSUS":"c386ins","consensus_386seqs_CONSENSUS":"c386","consensus_29seqs_CONSENSUS":"c29"}.get(x,x.split("|")[0])
rows=[x for f in("c12","c386ins","c386","c29") for x in n if fam(x)==f]
keep=[i for i in range(len(s[n[0]])) if any(s[x][i]!="-" for x in rows)]
open("view/p2_386_vs_12.aln.fa","w",newline="\n").write("".join(">%s\n%s\n"%(x,"".join(s[x][i] for i in keep)) for x in rows))
c=s["consensus_12seqs_CONSENSUS"];a=c.find("GTTGGTTAAGAGTTGGCTTAAGAG");assert a>0
L=lambda x:s[x][a:a+12];I=lambda x:s[x][a+12:a+24]
with open("view/p2_repeat_halves.aln.fa","w",newline="\n") as o:
    for f in("c12","c386ins","c386"):
        r=[x for x in rows if fam(x)==f]
        for x in r:o.write(">%s|left_12nt\n%s\n"%(x.replace("_CONSENSUS",""),L(x)[:5]+"-"+L(x)[5:]))
        for x in r:o.write(">%s|insertion\n-%s\n"%(x.replace("_CONSENSUS",""),I(x)))
with open("tables/p2_insertion_letters.tsv","w",newline="\n") as o:
    o.write("subfamily\trandom_copies\tposition\tbase_in_consensus\tcounts\n")
    for sf,m in(("consensus_12seqs","TTGGCTTAAGAG"),("consensus_386seqs_ins","TTGGCTTGGGA"),("consensus_386seqs","CTGGCTTGGGA")):
        N,S,C,cols=plate("hla",sf,"rand100");u="".join(C[i] for i in cols);p=re.search("GGTTAAGA[GA]"+m,u).start()+9
        q=[x for x in N if sum(S[x][cols[k]]!="-" for k in range(p,p+len(m)))>=8]
        maj=""
        for k in range(len(m)):
            t=Counter(S[x][cols[p+k]].upper() for x in q);maj+=t.most_common(1)[0][0];o.write("%s\t%d\t%d\t%s\t%s\n"%(sf,len(q),k+1,m[k]," ".join("%s:%d"%z for z in t.most_common())))
        print(sf,len(q),"copies; consensus",m,"commonest base in random copies",maj)
