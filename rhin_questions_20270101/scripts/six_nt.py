"""6 nt GGTCGC before the B box in copies of consensus_28seqs / 47seqs, by length between GAGCAACAG and the B box region; also the base signature TGC/TTT after the insertion."""
from step2 import plate,cnt
o=open("tables/p1_six_nt.tsv","w",newline="\n");o.write("subfamily\tplate\tcopies\twith_6nt\twithout\tunclear\n")
for sf in("consensus_28seqs","consensus_47seqs"):
    for k in("top100","rand100"):
        n,s,c,cols=plate("hla",sf,k);u="".join(c[i] for i in cols);a=u.find("GAGCAACAG");b=u.find("CGGTTCGATTCCC")+13
        base=22;v=[0,0,0]
        for x in n:
            if cnt(s[x][cols[a-12]:cols[a]])<9 or cnt(s[x][cols[b]:cols[min(b+10,len(cols)-1)]])<7: continue
            q=cnt(s[x][cols[a]:cols[b-1]+1]);v[0 if 26<=q<=30 else 1 if 20<=q<=24 else 2]+=1
        o.write("%s\t%s\t%d\t%d\t%d\t%d\n"%(sf,k,sum(v),*v))
