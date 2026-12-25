import json,gzip,ast
from fractions import Fraction
from itertools import combinations,product
from collections import Counter
from pathlib import Path
import numpy as np
from geometry import graph
w=json.loads(gzip.decompress(Path('witness.json.gz').read_bytes()))
U={}
def quotient(vals,keys,E,spin):
  idx={x:i for i,x in enumerate(keys)}
  hi=Fraction(0)
  # actual row on given mask; no sparse matrix or eigensolver
  for i,m in enumerate(keys):
    s=0
    for a,b,c in E:
      if ((m>>a)^(m>>b))&1:
        s+=c*vals[idx[m^(1<<a)^(1<<b)]]
        if spin:s+=c*vals[i]
    hi=max(hi,Fraction(s,vals[i]))
  return -((-hi.numerator*10**7)//hi.denominator)
for sk,vals in w.items():
 k=ast.literal_eval(sk); assert min(vals)>0
 if k[0]=='one':
   N,e=k[1]; sites=list(range(N));h=1; E=[(*ab,c)for ab,c in e];spin=False
 elif k[0]=='globalHCB':
   N,e=k[1];sites=list(range(N));h=k[2];E=[(*ab,c)for ab,c in e];spin=False
 elif k[0]=='sqK':
   sites=[i for i in range(9)if k[1]>>i&1];h=k[2];E=[(a,b,1)for a,b in combinations(sites,2)if abs(a//3-b//3)+abs(a%3-b%3)==1];spin=False
 elif k[0]=='sqP':
   sites=[i for i in range(9)if not(k[1]>>i&1)];h=(len(sites)+1)//2;E=[(a,b,54 if 4 in (a,b)else 3)for a,b in combinations(sites,2)if abs(a//3-b//3)+abs(a%3-b%3)==1];spin=True
 else:
   assert k[0]=='doubleP'; E=k[1];N=1+max(max(a,b)for a,b,c in E);sites=[i for i in range(N)if not(k[2]>>i&1)];h=(len(sites)+1)//2;spin=True
 E=[(a,b,c)for a,b,c in E if a in sites and b in sites]
 masks=[sum(1<<i for i in C)for C in combinations(sites,h)];assert len(masks)==len(vals)
 U[sk]=quotient(vals,masks,E,spin)
print("independent exact row-sum proof for",len(U),"positive vectors",sum(map(len,w.values())),"rows")
# Replay author's aggregation using independent row quotient and cross-check each sparse matrix construction against the row quotient.
import sys
sys.argv=['certify.py','--verify']
s=Path('certify.py').read_text()
needle='assert F(upper,DEN)>=r'
assert s.count(needle)==1
s=s.replace(needle,needle+'\n assert upper==INDEPENDENT[key]')
exec(compile(s,'certify.py','exec'),{'INDEPENDENT':U,'__name__':'__main__'})
