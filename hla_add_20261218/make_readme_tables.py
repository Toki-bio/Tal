#!/usr/bin/env python3
"""Tables for hla_add_20261218/README.md, read from the published files of this run and of hla_hlabank_20261030.
Run from the Tal repo root: python hla_add_20261218/make_readme_tables.py"""
import gzip
import os
from collections import Counter

NEW, OLD = "hla_add_20261218", "hla_hlabank_20261030"


def verdicts(path):
    op = gzip.open if path.endswith(".gz") else open
    out = {}
    with op(path, "rt", encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            out[p[0]] = (p[1], p[2], p[3], p[4])
    return out


def reason_class(v, r):
    if "same flank sequence at the same place" in r:
        return "not SINE: same flank at the same place in many copies"
    if "flanks shared" in r:
        return "not SINE: flanks shared with another copy"
    if r.startswith("not assigned"):
        return "not SINE: not assigned to a subfamily"
    if v == "grey" and ("masked" in r or "untestable" in r):
        return "grey: flanks masked (repeat) or untestable"
    if v == "SINE":
        return "SINE"
    return "%s: %s" % (v, r)


def firm(path):
    d = {}
    with open(path, encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            d[p[0]] = int(p[1])
    return d


fam = {}
with open(os.path.join(NEW, "families.tsv"), encoding="utf-8") as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            fam[p[0]] = p[1]

new = verdicts(os.path.join(NEW, "loci_verdict.tsv.gz"))
old = verdicts(os.path.join(OLD, "loci_verdict.tsv.gz"))

print("### Verdict totals (source: %s/loci_verdict.tsv.gz)\n" % NEW)
print("| | copies |\n|---|---|")
print("| copies in the list | {:,} |".format(len(new)))
print("| assigned to a subfamily | {:,} |".format(sum(1 for v in new.values() if v[1] == "assigned")))
c = Counter(v[2] for v in new.values())
for k, lab in (("SINE", "SINE loci"), ("grey", "grey zone"), ("not_SINE", "not SINE")):
    print("| {} | {:,} |".format(lab, c[k]))

print("\n### Per family, assigned copies (source: %s/loci_verdict.tsv.gz, families.tsv)\n" % NEW)
print("| family | subfamilies with copies | assigned | SINE | grey | not SINE |\n|---|---|---|---|---|---|")
pf = {}
for sf, st, v, r in new.values():
    if st != "assigned":
        continue
    f = fam.get(sf, "?")
    d = pf.setdefault(f, {"sf": set(), "n": 0, "SINE": 0, "grey": 0, "not_SINE": 0})
    d["sf"].add(sf); d["n"] += 1; d[v] += 1
for f in sorted(pf):
    d = pf[f]
    print("| {} | {} | {:,} | {:,} | {:,} | {:,} |".format(f, len(d["sf"]), d["n"], d["SINE"], d["grey"], d["not_SINE"]))

print("\n### Verdict reasons, this run against hla_hlabank_20261030 (sources: both loci_verdict files)\n")
cn = Counter(reason_class(v, r) for sf, st, v, r in new.values())
co = Counter(reason_class(v, r) for sf, st, v, r in old.values())
print("| verdict and reason | hla_hlabank_20261030 | this run |\n|---|---|---|")
for k in sorted(set(cn) | set(co)):
    print("| {} | {:,} | {:,} |".format(k, co[k], cn[k]))

print("\n### Copies in both runs whose verdict reason changed (top 10)\n")
tr = Counter()
for cp, (sf, st, v, r) in new.items():
    if cp in old:
        a, b = reason_class(old[cp][2], old[cp][3]), reason_class(v, r)
        if a != b:
            tr[(a, b)] += 1
print("| hla_hlabank_20261030 | this run | copies |\n|---|---|---|")
for (a, b), n in tr.most_common(10):
    print("| {} | {} | {:,} |".format(a, b, n))
print("\nCopies in both lists: {:,}; only in hla_hlabank_20261030: {:,}; only in this run: {:,}.".format(
    sum(1 for k in new if k in old), sum(1 for k in old if k not in new), sum(1 for k in new if k not in old)))

fn, fo = firm(os.path.join(NEW, "summary.by_subfam.tsv")), firm(os.path.join(OLD, "summary.by_subfam.tsv"))
print("\n### Firm copies per subfamily, changes of 100 or more or to 0 (source: both summary.by_subfam.tsv)\n")
print("| subfamily | hla_hlabank_20261030 | this run | change |\n|---|---|---|---|")
for sf in sorted(set(fn) | set(fo), key=lambda s: -abs(fn.get(s, 0) - fo.get(s, 0))):
    a, b = fo.get(sf, 0), fn.get(sf, 0)
    if abs(b - a) >= 100 or (a > 0 and b == 0):
        print("| {} | {:,} | {:,} | {:+,} |".format(sf, a, b, b - a))
