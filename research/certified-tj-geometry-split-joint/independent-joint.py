# Independent pointwise joint Perron proof using literal Python integer row sums.
import json,gzip,ast
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import numpy as np
s=Path('joint.py').read_text()
# Verify every joint row directly from hole masks, rather than accept scipy dot.
needle='m=A@q\n Z=max(F(int(a),QH*int(b))+J*p for a,b,p in zip(m,q,P))'
assert s.count(needle)==1
s=s.replace(needle,'''m=A@q
 Z=max(F(int(a),QH*int(b))+J*p for a,b,p in zip(m,q,P))
 # Independent literal adjacency from physical edges and hole flip.
 masks=[sum(1<<i for i in C)for C in combinations(range(N),h)]
 idx={x:i for i,x in enumerate(masks)}
 yy=[]
 for mask in masks:
  row=sum(int(c)*int(q[idx[mask^(1<<a)^(1<<b)]]) for (a,b),c in H.items() if ((mask>>a)^(mask>>b))&1)
  yy.append(row)
 assert yy==list(map(int,m))
 assert max(F(a,QH*int(b))+J*p for a,b,p in zip(yy,q,P))==Z
 print("independent literal joint rows",name,len(masks),flush=True)''')
import sys
sys.argv=['joint.py','--verify']
exec(compile(s,'joint.py','exec'))
