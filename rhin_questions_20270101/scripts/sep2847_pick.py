import random,sys
from sep2847 import rd,C28,C47
random.seed(1);L=["00000","00100","01100","11100","11110","11111"];g={h:[] for h in L}
for l in open("sep2847_sites.tsv"):
    a=l.rstrip().split("\t");h=a[2][:3]+a[2][4:]
    if h in g and int(a[3])>=112:g[h].append((a[0],a[1]))
s={}
for f in sys.argv[1:]:
    for h,q,_ in rd(f,""):s[h]=q
print(">consensus_28seqs\n%s\n>consensus_47seqs\n%s"%(C28,C47))
for i,h in enumerate(L):
    for n,lab in random.sample(g[h],15):print(">step%d_%s_as%s\n%s"%(i,n.split("|")[0].replace("@U@","_"),lab,s[n]))
