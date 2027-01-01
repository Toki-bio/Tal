#!/usr/bin/env python3
"""Numbers for the Kramerov points. Reads work/*.m8, work/heads_all.frame.aln.fa, work/r1_sel.aln.fa, da.tsv; writes tables/*.tsv"""
import os, re, statistics as st
from collections import Counter, defaultdict
W="work/"; os.makedirs("tables",exist_ok=True)
def fa(p):
    d={};n=None
    for l in open(p,encoding="utf-8"):
        l=l.strip()
        if l.startswith(">"): n=l[1:].split()[0]; d[n]=[]
        elif n: d[n].append(l)
    return {k:"".join(v).upper() for k,v in d.items()}
def iso(t): return re.sub(r"^.*tRNA-([A-Za-z]+)-.*$",r"\1",t)
def hits(p):
    best=defaultdict(dict)   # query -> isotype -> (bits,gene,ident,len,qs,qe)
    for l in open(p,encoding="utf-8"):
        f=l.rstrip("\n").split("\t")
        b=float(f[11]); i=iso(f[1]); cur=best[f[0]].get(i)
        if cur is None or b>cur[0]: best[f[0]][i]=(b,f[1].replace("Homo_sapiens_",""),f[2],f[3],f[6],f[7])
    return best
def nulls(p):
    m=defaultdict(float)
    for l in open(p,encoding="utf-8"):
        f=l.rstrip("\n").split("\t"); q=re.sub(r"-shuffled-\d+$","",f[0]); m[q]=max(m[q],float(f[11]))
    return m
def main():
    # 1a consensus units
    h=hits(W+"cons_units.vs_trna.m8"); nu=nulls(W+"cons_units.shuf.vs_trna.m8"); L=fa(W+"cons_units.fa")
    with open("tables/p1_units.tsv","w",encoding="utf-8",newline="\n") as o:
        o.write("unit\tnt\tbest_tRNA\tident\tbp\tbits\tbest_Ile\tIle_ident\tIle_bp\tIle_bits\tbits_behind\tnull_max\n")
        for q in L:
            if len(L[q])<40: continue
            d=h.get(q,{}); b=max(d.values()) if d else (0,"-","-","-","","" ); i=d.get("Ile",(0,"-","-","-","",""))
            o.write("\t".join(map(str,[q,len(L[q]),b[1],b[2],b[3],b[0],i[1],i[2],i[3],i[0],round(b[0]-i[0],1),round(nu[q],1)]))+"\n")
    # 1b copies
    h=hits(W+"heads_all.vs_trna.m8"); nu=nulls(W+"heads_all.shuf.vs_trna.m8"); H=fa(W+"heads_all.fa")
    g=defaultdict(list)
    for q in H: g[q.split("|")[0]].append(q)
    with open("tables/p1_copies.tsv","w",encoding="utf-8",newline="\n") as o:
        o.write("subfamily\tcopies\tabove_chance\tbest_Ile\tbest_Lys\tbest_Pro\tbest_other\tmost_common_other\tmedian_best_bits\tmedian_Ile_bits\tmedian_null\n")
        for s,qs in g.items():
            c=Counter();bb=[];ib=[];nn=[]
            for q in qs:
                d=h.get(q,{})
                best=max(d.items(),key=lambda x:x[1][0]) if d else ("none",(0,))
                bb.append(best[1][0]); ib.append(d.get("Ile",(0,))[0]); nn.append(nu[q])
                if best[1][0]>nu[q]: c[best[0]]+=1
            oth=Counter({k:v for k,v in c.items() if k not in("Ile","Lys","Pro")})
            o.write("\t".join(map(str,[s,len(qs),sum(c.values()),c["Ile"],c["Lys"],c["Pro"],sum(oth.values()),
                " ".join("%s %d"%x for x in oth.most_common(3)),round(st.median(bb),1),round(st.median(ib),1),round(st.median(nn),1)]))+"\n")
    # 2 insertion: frame columns 32-43 (1-based) after GGTTAAGAG; preceding 20-31
    A=fa(W+"heads_all.frame.aln.fa"); INS=slice(31,43); PRE=slice(19,31)
    def same(a,b):
        p=[(x,y) for x,y in zip(a,b) if x!="-" and y!="-"]; return sum(x==y for x,y in p),len(p)
    with open("tables/p2_insertion.tsv","w",encoding="utf-8",newline="\n") as o:
        o.write("subfamily\tcons_preceding\tcons_insertion\tcons_match\tcopies\twith_insertion\tcopies_median_match_preceding\tcopies_median_match_other_windows\n")
        for s in ["c28","c47","c12","c10b","c10nt","c386","c386ins","c29","hla020"]:
            c=A[s+"_CONS"]; cm=same(c[INS],c[PRE])
            rows=[q for q in A if q.startswith(s+"|")]; w=[];m=[];ot=[]
            for q in rows:
                x=A[q]; ins=x[INS]
                if 12-ins.count("-")>=9:
                    w.append(q); m.append(same(ins,x[PRE])[0])
                    ung=(x[:31]+x[43:]).replace("-","")
                    i2=ins.replace("-","")
                    vals=[sum(a==b for a,b in zip(i2,ung[k:k+len(i2)])) for k in range(len(ung)-len(i2)+1) if not 15<=k<=23]
                    if vals: ot.append(st.mean(vals))
            o.write("\t".join(map(str,[s,c[PRE],c[INS],"%d/%d"%cm,len(rows),len(w),st.median(m) if m else "-",round(st.median(ot),1) if ot else "-"]))+"\n")
    # 2b where does the consensus insertion match best in its own head (ungapped scan, both strands not needed)
    with open("tables/p2_scan.tsv","w",encoding="utf-8",newline="\n") as o:
        o.write("subfamily\tinsertion\tbest_window\tmatches\tstart_in_head_without_insertion\tsecond_best\n")
        for s in ["c28","c47","c12","c10b","c10nt","c386","c386ins"]:
            c=A[s+"_CONS"]; i2=c[INS].replace("-",""); ung=(c[:31]+c[43:]).replace("-","")
            v=sorted(((sum(a==b for a,b in zip(i2,ung[k:k+len(i2)])),k) for k in range(len(ung)-len(i2)+1)),reverse=True)
            far=[x for x in v if abs(x[1]-v[0][1])>2]
            o.write("\t".join(map(str,[s,i2,ung[v[0][1]:v[0][1]+len(i2)],"%d/%d"%(v[0][0],len(i2)),v[0][1]+1,"%d/%d at %d"%(far[0][0],len(i2),far[0][1]+1)]))+"\n")
    # 3 r1 alignment
    R=fa(W+"r1_sel.aln.fa"); a=R["rsiP1_CONS_r1"]; b=R["hla020_CONS_r1"]
    print("aln cols",len(a)); 
    for k in range(0,len(a),110): print("ile ",[v for n,v in R.items() if "Ile" in n][0][k:k+110]); print("rsi ",a[k:k+110]); print("hla ",b[k:k+110]); print()
    # r6 comparison from his alignment
    D=fa("fa/Consensus_Rhin_Hla_and_Rsi_v1.aln.fa"); q=D["r5_r6_short_hla"]
    with open("tables/p1_r6.tsv","w",encoding="utf-8",newline="\n") as o:
        o.write("consensus\tcompared_nt\tidentity_pct\n"); res=[]
        for n in ["r6_Rsi","r5_r6_Rsi","r5_r6_long_hla","r5_27seqs_hla","r5_Rsi","r5_r3_P34_hla","r8_hla","r8_Rsi"]:
            m,t=same(q,D[n]); res.append((100*m/t,t,n))
        for p,t,n in sorted(res,reverse=True): o.write("%s\t%d\t%.1f\n"%(n,t,p))

if __name__=="__main__": main()
