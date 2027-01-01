"""Independent conversion of certified raw integers and comparison with full-row output."""
import csv
from pathlib import Path
from fractions import Fraction as Q
import struct
import sys

assert __debug__
base=Path(sys.argv[1])
aud=[s.split() for s in (base/"audit/audit.txt").read_text().splitlines()]
words={x[1]:x[2:] for x in aud if x[0]=="ground"}
fields={(x[1],int(x[2])):x[3:] for x in aud if x[0]=="field"}
energies={}
def bits(a,b,n):
    fmt=">d" if n==64 else ">f"
    buf=struct.pack(fmt,float((a+b)/2))
    word=int.from_bytes(buf,"big")
    prev,x,nxt=sorted(Q(struct.unpack(fmt,(word+i).to_bytes(n//8,"big"))[0]) for i in [-1,0,1])
    assert prev+x<2*a<=2*b<x+nxt
    return buf.hex()

with open(base/"runs.txt") as f:
    next(f)
    for line in f:
        c,k,n,step,alpha,l,u=line.split()
        m=int(c[:-1])//2-int(k)
        l,u=Q(int(l),2**80),Q(int(u),2**80)
        assert l<=u<=l+Q(4,2**80)
        energies[c,m]=l,u

with open("bounds.csv","w") as b,open("fields.csv","w") as g:
    w=csv.writer(b,lineterminator="\n")
    v=csv.writer(g,lineterminator="\n")
    w.writerow("instance raw_lower raw_upper site_lower site_upper site_display control_or_gain".split())
    v.writerow("cell m lower_h upper_h binary64 display".split())
    for c in ["8P","12P","16P","20O","20P","24P","200O","200P"]:
        n=int(c[:-1])
        if n<200:
            x,y=energies[c,0]
            assert [bits(x/d,y/d,p) for d in (1,4,4*n) for p in (32,64)]==words[c]
            prev=0
            for m in range(n//2):
                a=(energies[c,m+1][0]-energies[c,m][1])/4
                z=(energies[c,m+1][1]-energies[c,m][0])/4
                assert prev<a<=z and fields[c,m]==[str(a),str(z),bits(a,z,64)]
                prev=z
                v.writerow([c,m,a,z,bits(a,z,64),float(a)])
        else:
            l=int((base/"taper.log").read_text().split()[-2])
            x=2*Q(l,2**36)-(c=="200O")
            y=10*energies["20O",0][1]-Q(54,13)
            expected,=[s for s in (base/"audit/strong.txt").read_text().splitlines() if s.startswith("strong "+c)]
            assert [x,y,x/800,y/800]==list(map(Q,expected.split()[2:]))
        w.writerow([f"Heisenberg/chain_{n}_{c[-1]}",x,y,x/(4*n),y/(4*n),float(x/(4*n)) if n!=200 else "interval","control" if n==8 else "gain"])
assert len(fields)==50 and len(energies)==57
