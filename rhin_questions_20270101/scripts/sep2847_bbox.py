"""Per ladder step: exact 11-14 nt word between GGTTCGA-like B box and GCCC, counted by plain string search."""
import sys,re
from collections import Counter,defaultdict
from sep2847 import rd
L=["00000","00100","01100","11100","11110","11111"];st={}
for l in open("sep2847_sites.tsv"):
    a=l.rstrip().split("\t");st[a[0]]=a[2][:3]+a[2][4:]
c=defaultdict(Counter)
for f in sys.argv[1:]:
    for h,s,_ in rd(f,""):
        if st.get(h) in L:
            m=re.search("GGTT[CT][GA]A([ACGT]{3,7}?)GCC[CT]",s[55:100]);c[st[h]][m.group(1) if m else "not readable"]+=1
print("step\tcopies\treadable\tTTCCCG\tTTCCCA\tGTCCA\tGTCCG\tGTCCCA\ttop words")
for h in L:
    n=sum(c[h].values());r=n-c[h]["not readable"];print(h,n,r,*("%.1f"%(100*c[h][w]/r) for w in("TTCCCG","TTCCCA","GTCCA","GTCCG","GTCCCA")),[(a,b) for a,b in c[h].most_common(9)if a!="not readable"],sep="\t")
