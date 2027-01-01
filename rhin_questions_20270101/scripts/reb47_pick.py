"""Random last-step copies (11111, >=112 sites aligned): 1000 to build from, 1000 other ones to check, 60 more to show."""
import random,sys
from sep2847 import rd
random.seed(47)
k=[a[0] for a in (l.rstrip().split("\t") for l in open("sep2847_sites.tsv")) if a[2][:3]+a[2][4:]=="11111" and int(a[3])>=112]
s={h:q for h,q,_ in rd(sys.argv[1],"")};random.shuffle(k);print(len(k),"eligible")
for f,x in(("reb47_build.fa",k[:1000]),("reb47_check.fa",k[1000:2000]),("reb47_show.fa",k[2000:2060])):
    open(f,"w").write("".join(">%s\n%s\n"%(h.split("|")[0].replace("@U@","_"),s[h]) for h in x))
