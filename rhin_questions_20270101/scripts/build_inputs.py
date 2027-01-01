#!/usr/bin/env python3
"""Inputs for the Kramerov points (email 2026-12-31). Reads published plates in the Tal repo, writes work/.
Heads = consensus positions 1 .. end of the B-box motif GGTTCG..TCCC + 8, cut from every copy of the top100 plates.
r1 units = consensus positions 1 .. (start of the last GATGGCTCAG - 9): tRNA head of unit 1 + body + linker, before the r3 head."""
import os
import re

TAL = "C:/work/Tal"
HLA = TAL + "/hla_mono_20261218/alignments/hla_%s_top100.aln.fa"
RSI = TAL + "/rsi_final_20261102/alignments/rsi_%s_top100.aln.fa"
OUT = "C:/work/Raks_COI/results/kramerov_rhin_20261231/work"
HEAD_SF = ["consensus_28seqs", "consensus_47seqs", "consensus_386seqs_ins", "consensus_386seqs", "consensus_12seqs",
           "consensus_10seqs_b", "consensus_10seqs_noterm", "consensus_29seqs", "r1_r3_P1_hla020"]
SHORT = {"consensus_28seqs": "c28", "consensus_47seqs": "c47", "consensus_386seqs_ins": "c386ins", "consensus_386seqs": "c386",
         "consensus_12seqs": "c12", "consensus_10seqs_b": "c10b", "consensus_10seqs_noterm": "c10nt", "consensus_29seqs": "c29",
         "r1_r3_P1_hla020": "hla020", "r1_r3_P1": "rsiP1"}


def read_aln(path):
    names, seqs = [], {}
    for line in open(path, encoding="utf-8"):
        line = line.strip()
        if line.startswith(">"):
            n = line[1:]
            names.append(n)
            seqs[n] = []
        elif line:
            seqs[n].append(line)
    return names, {k: "".join(v) for k, v in seqs.items()}


def cut(path, cons, end_rule):
    names, s = read_aln(path)
    c = s[cons]
    cols = [i for i, ch in enumerate(c) if ch not in "-."]
    ung = "".join(c[i] for i in cols).upper()
    end = end_rule(ung)
    a, b = cols[0], cols[end - 1]
    copies = [n for n in names if n not in (cons, cons + "_extended")]
    out = [(n, re.sub(r"[-.]", "", s[n][a:b + 1]).upper()) for n in copies]
    return ung[:end], out


def head_end(u):
    m = list(re.finditer(r"GGTTCG[AG][AT][TC]CC", u[:140]))
    if not m:
        raise SystemExit("no B box in " + u[:100])
    return min(len(u), m[0].end() + 8)


def r1_end(u):
    j = u.rfind("GATGGCTCAG")
    return j - 9


def even(lst, k):
    if len(lst) <= k:
        return lst
    step = len(lst) / k
    return [lst[int(i * step)] for i in range(k)]


def main():
    os.makedirs(OUT, exist_ok=True)
    allheads = open(os.path.join(OUT, "heads_all.fa"), "w", encoding="utf-8", newline="\n")
    sel = open(os.path.join(OUT, "heads_sel.fa"), "w", encoding="utf-8", newline="\n")
    cons_heads = open(os.path.join(OUT, "cons_heads.fa"), "w", encoding="utf-8", newline="\n")
    for sf in HEAD_SF:
        ch, cps = cut(HLA % sf, sf, head_end)
        cons_heads.write(">%s_CONS\n%s\n" % (SHORT[sf], ch))
        sel.write(">%s_CONS\n%s\n" % (SHORT[sf], ch))
        for n, x in cps:
            if len(x) >= 40:
                allheads.write(">%s|%s\n%s\n" % (SHORT[sf], n, x))
        for n, x in even([p for p in cps if len(p[1]) >= 40], 12):
            sel.write(">%s|%s\n%s\n" % (SHORT[sf], n, x))
        print(sf, "head", len(ch), "copies", len(cps))
    for f in (allheads, sel, cons_heads):
        f.close()

    r1 = open(os.path.join(OUT, "r1_sel.fa"), "w", encoding="utf-8", newline="\n")
    for path, sf in ((RSI % "r1_r3_P1", "r1_r3_P1"), (HLA % "r1_r3_P1_hla020", "r1_r3_P1_hla020")):
        cu, cps = cut(path, sf, r1_end)
        r1.write(">%s_CONS_r1\n%s\n" % (SHORT[sf], cu))
        for n, x in even([p for p in cps if len(p[1]) >= 100], 30):
            r1.write(">%s|%s\n%s\n" % (SHORT[sf], n, x))
        print(sf, "r1 part", len(cu), "copies", len(cps))
    r1.close()


if __name__ == "__main__":
    main()
