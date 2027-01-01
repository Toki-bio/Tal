#!/usr/bin/env python3
"""Writes rhin_questions_20270101/index.html from tables/*.tsv. Run from the Tal repo root."""
import csv
from urllib.parse import quote
F="rhin_questions_20270101"
def t(n):
    r=list(csv.reader(open("%s/tables/%s.tsv"%(F,n),encoding="utf-8"),delimiter="\t"));return r[0],r[1:]
def d(n): h,r=t(n);return{x[0]:dict(zip(h,x)) for x in r}
def view(p,title): return "https://toki-bio.github.io/MSA-viewer/?url=%s&amp;title=%s"%(quote("https://raw.githubusercontent.com/Toki-bio/Tal/main/"+p,safe=""),quote(title))
def btn(f,txt): return '<a class="btn" href="%s">%s</a>'%(view("%s/%s.aln.fa"%(F,f),txt),txt)
def pl(sp,sf,k): return '<a href="%s">%s %s</a>'%(view("%s/alignments/%s_%s_%s.aln.fa"%({"hla":"hla_mono_20261218","rsi":"rsi_final_20261102"}[sp],sp,sf,k),"%s %s %s"%(sp,sf,k)),sf,k.replace("100",""))
def tab(h,r,k=1): return "<table class='tbl'><thead><tr>%s</tr></thead><tbody>%s</tbody></table>"%("".join("<th>%s</th>"%x for x in h),"".join("<tr>%s</tr>"%"".join("<td%s>%s</td>"%(" class='num'" if i>=k else "",x) for i,x in enumerate(q)) for q in r))
rep=d("p1_repair");N={"c28":"consensus_28seqs","c47":"consensus_47seqs","c386ins":"consensus_386seqs_ins","c386":"consensus_386seqs"}
G={r[0]:float(r[5]) for r in (l.rstrip('\n').split('\t') for l in open('rhin_questions_20270101/tables/p2_gapped.tsv',encoding='utf-8')) if r[0]!='comparison'}
_,gc=t("p1_386_gapcost");NG=sum(r[0]=="c386" for r in gc);from collections import Counter
def IL(h): return sum(r[0]==h and r[3].startswith("Ile") for r in gc)
def GC(h): return ", ".join("%s %d"%z for z in Counter(r[3].split("-")[0] for r in gc if r[0]==h).most_common())
v44=[]
for l in open(F+"/p3_43nt.aln.fa"):
    if l[0]==">": v44.append([l[1:].strip(),""])
    else: v44[-1][1]+=l.strip()
(n1,a1),(n2,a2)=v44[:2];k0=a1.index("-");k1=len(a1)-len(a1[k0:].lstrip("-"));kk=[i for i in range(len(a1)) if a2[i]!="-" or a1[i]!="-"]
g=lambda s:"".join(s[i] for i in kk if i<k0)+"<mark>"+"".join(s[i] for i in kk if k0<=i<k1)+"</mark>"+"".join(s[i] for i in kk if i>=k1)
assert sum(a2[i]!="-" for i in range(k0,k1)) ==43
FIG='<div class="seq">rsi r1_r3_P1       %s\nhla r5_r3_hla020   %s</div>'%(g(a1),g(a2))
W={"asis":"as it is","insertion_removed":"12-nt insertion removed","6nt_restored":"6 nt restored","insertion_removed_6nt_restored":"insertion removed, 6 nt restored","insertion_removed_11nt_restored":"insertion removed, 11 nt restored"}
rr=[[N[k.split("|")[0]],W[k.split("|")[1]],v["best_tRNA"],v["best_bits"],v["Ile_bits"],v["null_max_of_200"]] for k,v in rep.items() if k.split("|")[0] in N]
un=d("p1_units");lr=[[c,un[c+"|left"]["Ile_bits"],un[c+"|right"]["Ile_bits"]] for c in("consensus_10seqs_b","consensus_10seqs_noterm","consensus_12seqs","consensus_29seqs","r5_r3_P34_hla","r5_r6_long_hla","r5_r5_P48_hla","r1_r3_P1_Rsi","r5_r5_Rsi","r5_r6_Rsi")]
_,r6=t("p1_r6_units");_,rc=t("p2_recount");ch=d("p2_chance")
SC={"consensus_12seqs":"c12","consensus_10seqs_b":"c10b","consensus_10seqs_noterm":"c10nt","consensus_28seqs":"c28","consensus_47seqs":"c47","consensus_386seqs_ins":"c386ins","consensus_386seqs":"c386"}
ins=[[r[0],r[2],r[3],r[4],r[5]]+([ch[SC[r[0]]]["match_to_preceding_12"],ch[SC[r[0]]]["chance_of_this_match_or_better_(shuffled_insertion)"]] if r[0] in SC else["&ndash;","&ndash;"]) for r in rc if r[1]=="rand100"]
b=[r for r in rc if r[0]=="consensus_10seqs_b" and r[1]=="rand100"][0]
_,r15=t("p3_r1_or_r5");_,bl=t("p3_plates");R={r[0]:r for r in r15};BL={(r[0].split()[0],r[1]):r for r in bl}
h20=R["hla r5_r3_hla020"];c1=R["rsi r1_r3_P1"];c5=R["rsi r5_27seqs"];x,y=BL["hla","rand100"],BL["rsi","rand100"];cp=d("p1_copies")
_,sx=t("p1_six_nt");S6={(r[0],r[1]):r for r in sx};s28,s47=S6["consensus_28seqs","rand100"],S6["consensus_47seqs","rand100"]
_,st=t("sep2847_steps");stn=sum(int(r[1]) for r in st)
SN=["as consensus_28seqs","6 nt GGTCGC lost","+ GTGCGAG to GTGTGAG","+ GTGTGAG to GTTTGAG","+ GAGCTGCCG to GAGCAGCCG","+ CAGGTGGCAGG to CAGGTAGCAGG (as consensus_47seqs)","other combinations"]
sr=[[n,"{:,}".format(int(r[1])),"{:,}".format(int(r[3])),"{:,}".format(int(r[4])),r[5]] for n,r in zip(SN,st)]
import re
ck={m[0]:["{:,}".format(int(x)) for x in m[1:]] for m in re.findall(r"^(.+?): (\d+) copies, rebuilt better (\d+), current better (\d+)",open(F+"/tables/cons47_rebuilt_check.txt").read(),re.M)}
pr={(x[0],x[1][5:].replace("_human","")):x[2:] for x in (l.rstrip().split("\t") for l in open(F+"/tables/p1_386_pairs.txt")) if len(x)==7}
css=open("hla_hlabank_20261030/consensuses.html",encoding="utf-8").read().split("<style>")[1].split("</style>")[0].replace("main { max-width:1100px; margin:0 auto; padding:28px 24px; }","main { padding:28px 32px; }\np, li { max-width:120ch; }")+"\n.tbl{width:auto;max-width:100%}.seq{font-family:ui-monospace,Consolas,monospace;font-size:.85rem;white-space:pre;margin:10px 0}.btn{margin:0 6px 6px 0}mark{background:#ffe08a}"
page=f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Rhin: tRNA source, 12-nt insertion, r1 unit</title><style>{css}</style></head><body>
<header><h1>Rhin: tRNA source, 12-nt insertion, r1 unit</h1><div class="sub"><i>Hipposideros larvatus</i> (hla) and <i>Rhinolophus sinicus</i> (rsi) &middot; consensuses and randomly chosen genomic copies</div></header><main>
<section class="card"><h2>1. Which tRNA?</h2>
<p><b>consensus_47seqs comes from tRNA-Ile, but this is seen from its relatives, not from its own best hit.</b> Taken alone, it scores almost equally with tRNA-Ser-GCT-5-1 ({un['consensus_47seqs|left']['bits']} bits), tRNA-Lys-TTT-5-1 and tRNA-Ile ({un['consensus_47seqs|left']['Ile_bits']} bits). consensus_28seqs has the same 12-nt insertion and differs from it in this unit by 3 substitutions and the 6 nt GGTCGC, and its best hit is clearly tRNA-Ile ({un['consensus_28seqs|left']['Ile_bits']} bits). The insertion and the lost 6 nt force two gaps into the alignment with tRNA-Ile and lower its score; with both undone, tRNA-Ile is the best hit.</p>
<p><b>consensus_28seqs and consensus_47seqs are two ends of one series, not two separate groups.</b> They differ at five substitutions and the 6-nt indel. In {stn:,} firm copies of both that can be read at five of these six sites, the changes come mostly in one order, and every intermediate step has thousands of copies. Mismatches to the consensus outside these sites fall from {st[0][5]} % at the first step to {st[5][5]} % at the last, so the 28 form is older and the 47 form younger. The sixth site (G to A before GCCC) is left out because it does not follow the others.</p>
<p>{btn('p1_ladder28_47','the six steps: both consensuses, 15 random copies per step')}</p>
{tab(['step','firm copies','assigned to 28','assigned to 47','mismatch outside the sites, %'],sr)}
<p><b>A consensus of the last step differs from consensus_47seqs at one place:</b> GGTTCGA<mark>GTCCA</mark>GCCC instead of GGTTCGA<mark>TTCCCA</mark>GCCC. Two separate sets of 1,000 random copies gave the same sequence. It fits {ck['last step'][1]} of {ck['last step'][0]} last-step copies better, but {ck['earlier steps and other'][2]} of {ck['earlier steps and other'][0]} other consensus_47seqs copies fit the present consensus better.</p>
<p>{btn('p1_cons47_rebuilt','present and rebuilt consensus_47seqs, 60 other random last-step copies')}</p>
<p><b>consensus_386seqs and 386seqs_ins: the tRNA search alone does not decide.</b> Undoing the indels gives another best tRNA each time, never Ile. Counted by matching bases alone, tRNA-Ile is among the closest ({pr['c386ins','Ile-AAT-1-1'][0]} of {pr['c386ins','Ile-AAT-1-1'][1]} for 386seqs_ins, {pr['c386','Ile-AAT-1-1'][0]} of {pr['c386','Ile-AAT-1-1'][1]} for 386seqs), but tRNA-Leu has as many matches, and Ile needs more gaps than tRNA-Pro. Aligned to each human tRNA separately over the whole unit, the order depends on how much a gap costs. With {NG} different gap costs tRNA-Ile is never first for 386seqs_ins ({GC('c386ins')}) and first {IL('c386')} times for 386seqs ({GC('c386')}). For consensus_28seqs it is first {IL('c28')} times and for consensus_29seqs {IL('c29')} times. The argument for Ile is their alignment with the heads of the other consensuses, which are Ile. Among 100 best copies of consensus_386seqs, {cp['c386']['best_Pro']} have tRNA-Pro as the best hit.</p>
<p>{btn('p1_cons47_cons28','cons_47 and cons_28: tRNAs, consensuses, 40 copies')} {btn('p1_cons386','cons_386 and 386_ins: tRNAs, consensuses, 40 copies')} {btn('p1_386_trnas','heads of 386, 386_ins, 28, 29, 47 with nine tRNAs')} {btn('p1_c386ins_pairs','386_ins: first tRNA and tRNA-Ile, each aligned separately')} {btn('p1_c386_pairs','386: first tRNA and tRNA-Ile, each aligned separately')}</p>
{tab(['consensus, first unit','state','best human tRNA','best, bits','tRNA-Ile, bits','best of 200 shuffles, bits'],rr,3)}
<h3>Left and right units</h3><p>The right units are closer to tRNA-Ile than the left ones in most composites, most clearly in the hla ones.</p>
<p>In rsi the units closest to tRNA-Ile are the single units r9 (93 % identity), r8 and r7 (86 %). In the composites the right units (75&ndash;77 %) and the left units (71&ndash;78 %) are about equally close.</p>
<p>{btn('p1_left_right_units','all left, right and single units with tRNA-Ile')} {btn('p1_rsi_stacks','rsi: tRNA-Ile with single, right and left units')}</p>
{tab(['composite consensus','left unit to tRNA-Ile, bits','right unit to tRNA-Ile, bits'],lr)}
<h3>r6_hla is a single r6 unit</h3><p>In the alignment file of 31 December 2026 it is named r5_r6_short_hla. It is closer to rsi r6 than to rsi r3. The right unit of r5_r3_P34_hla is nearly the same sequence, so it is also of r6 type, although its name says r3.</p>
<p>{btn('p1_r5r6short_vs_r6','r6_hla with rsi r6 and r3, 29 copies')}</p>
{tab(['hla unit','rsi unit','identity, %','gap positions'],r6,2)}</section>
<section class="card"><h2>2. Is the 12-nt insertion between boxes A and B a duplication of the sequence to its left?</h2>
<p><b>Yes for consensuses 10, 12, 28 and 47.</b> The insertion matches the 12 nt right before it at 8&ndash;9 of 12 positions, and no other place in the unit fits better. In 386seqs and 386seqs_ins the match is only 5&ndash;6 of 11, no better than chance; there the insertion is at the same place and resembles that of consensus_12seqs. Allowing one gap does not change this: {100*G['c386ins: left 12 nt vs insertion']:.0f} % of shuffled insertions match the left 12 nt as well as the real insertion of 386seqs_ins does, against {100*G['c12: left 12 nt vs insertion']:.2f} % for consensus_12seqs. Against the insertion of consensus_12seqs, only {100*G['c386ins insertion vs c12 insertion']:.2f} % of shuffled insertions do as well for 386seqs_ins and {100*G['c386 insertion vs c12 insertion']:.1f} % for 386seqs. So it is most likely the same insertion, changed later at its right end.</p>
<pre>insertion, consensus_12seqs        TTGGCTTAAGAG
insertion, consensus_386seqs_ins   TTGGCTTGGGA-
insertion, consensus_386seqs       CTGGCTTGGGA-</pre>
<p>{btn('p2_386_vs_12','386 forms under consensus_12seqs, and consensus_29seqs without the insertion')} {btn('p2_repeat_halves','left 12 nt and insertion, one under the other')}</p>
<div class="seq">consensus_29seqs        CTCA<mark>GTTGGTTAAGAG</mark>            CGCGAGC
consensus_12seqs        CTCA<mark>GTTGGTTAAGAG</mark><mark>TTGGCTTAAGAG</mark>CGCGAGC
consensus_10seqs_b      CTCA<mark>GTTGGTTAAGAG</mark><mark>CTTGCTCAAGAG</mark>TGCGAGC
consensus_28seqs, 47    CTCA<mark>GTTGGTTAAGAG</mark><mark>CTCGCTCAAGAG</mark>TGCGAGC (47: TTTGAGC)</div>
<p><b>consensus_10seqs_b is a mixture:</b> {b[3]} of {b[2]} random copies have the insertion and {b[4]} do not. The top-100 alignment shows only copies with it.</p>
<p>{btn('p2_insertion','insertion region: all consensuses and 82 random copies')}</p>
<p>Whole copies with flanks: {' &middot; '.join(pl('hla',s,'rand100') for s in('consensus_10seqs_b','consensus_12seqs','consensus_28seqs','consensus_29seqs'))}</p>
{tab(['subfamily','random copies','with insertion','without','unclear','match to the 12 nt before','chance of such a match'],ins)}</section>
<section class="card"><h2>3. Why does r1 of r1_r3_P1 (rsi) align badly with the hla units?</h2>
<p><b>The rsi unit is a true r1. The hla unit compared with it, the first unit of r5_r3_hla020, is of r5 type.</b> In the alignment file of 31 December 2026 this hla consensus is named r1_r3_P1_hla020. Between boxes A and B the rsi unit reads CTCCATGCTCCTAACTCCGAAGG, and the hla unit GCGAGCTCTGAGCAACAGGG, as in r5. Of {h20[3]} random hla copies {h20[5]} are closer to rsi r5 and {h20[4]} to rsi r1. The test calls known rsi copies correctly: r1 in {c1[4]} of {c1[3]}, r5 in {c5[5]} of {c5[3]}.</p>
<p><b>The second difference is further right.</b> hla has 43 nt after GGGCCAGTG that rsi lacks: present in {x[3]} of {x[2]} random hla copies, absent in {y[4]} of {y[2]} random rsi copies. So both consensuses represent their copies correctly.</p>
{FIG}
<p>{btn('p3_43nt','the 43 nt: both consensuses, 25 rsi and 25 hla copies')}</p>
<p>{btn('p3_r1_r5','first unit: consensuses rsi r1, rsi r5 and r5_r3_hla020, 20 copies of each')} {btn('p3_r1','longer first part of r1_r3_P1 (rsi) and r5_r3_hla020: consensuses, 20 copies of each')}</p>
<p>Whole copies with flanks: {pl('rsi','r1_r3_P1','rand100')} (rsi) &middot; {pl('hla','r5_r3_hla020','rand100')} (hla)</p>
{tab(['first unit of','consensus to rsi r1, %','consensus to rsi r5, %','random copies','closer to r1','closer to r5','tie'],r15)}</section>
<section class="card"><h2>How it was made</h2><p>Copies come from the random-100 alignments of the runs <a href="../hla_mono_20261218/report.html">hla_mono_20261218</a> and <a href="../rsi_final_20261102/report.html">rsi_final_20261102</a>, without copies marked grey, cut to the region in question; copies truncated at that region are left out. tRNAs: 419 human genes (hg19), searched with ssearch36. Alignments: MAFFT, localpair. Numbers: <code>tables/</code>, scripts: <code>scripts/</code> in this folder.</p></section>
</main></body></html>"""
open(F+"/index.html","w",encoding="utf-8",newline="\n").write(page)
