"""Ladder 28 -> 47 over 5 sites (site 82 left out: unlinked). tables/sep2847_steps.tsv: copies, label, background mismatch (age) per step; expected count if only two masters + random change."""
from collections import defaultdict
R=[l.rstrip().split("\t") for l in open("tables/sep2847_sites.tsv")]
F=[(r[2][:3]+r[2][4:],r[1],int(r[3]),int(r[4])) for r in R if set(r[2][:3]+r[2][4:])<=set("01")]
L=["00000","00100","01100","11100","11110","11111"];g=defaultdict(list)
for r in F:g[r[0]].append(r)
# per-site chance that a random change gives exactly the other master's base: background rate/3, generous = whole background rate 7 %
e=0.07;n0=len(g["00000"])/(1-e)**5;n1=len(g["11111"])/(1-e)**5
o=open("tables/sep2847_steps.tsv","w",newline="\n");o.write("step\tcopies\tpct_of_clear\tassigned_28\tassigned_47\tmismatch_pct\texpected_two_masters_generous\n")
for h in L+["other patterns"]:
    q=g[h] if h in g else [r for r in F if r[0] not in L]
    k=h.count("1");ex="" if h not in g else "%d"%(n0*e**k*(1-e)**(5-k)+n1*e**(5-k)*(1-e)**k)
    o.write("%s\t%d\t%.1f\t%d\t%d\t%.1f\t%s\n"%(h,len(q),100*len(q)/len(F),sum(r[1]=="28" for r in q),sum(r[1]=="47" for r in q),100*sum(r[3] for r in q)/sum(r[2] for r in q),ex))
o.close();print(len(F));print(open("tables/sep2847_steps.tsv").read())
for h in sorted(g,key=lambda h:-len(g[h])):
    if h not in L:print(h,len(g[h]),"%.1f"%(100*sum(r[3] for r in g[h])/sum(r[2] for r in g[h])))
