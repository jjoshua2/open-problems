from fractions import Fraction as F
from itertools import product,combinations
from math import factorial,floor,ceil
from collections import Counter
import json,hashlib
from pathlib import Path
import numpy as np
# Independent geometry via dual elementary triangles, not two-sublattice offset table.
for L,M in((4,5),(6,6),(12,18)):
 # Degree3 sites corresponding oriented elementary triangles, neighbors sharing edge.
 V=list(product(range(L),range(M),range(2)))
 def corners(v):
  x,y,s=v
  if s==0:return frozenset(((x,y),((x+1)%L,y),(x,(y+1)%M)))
  return frozenset((((x+1)%L,(y+1)%M),((x+1)%L,y),(x,(y+1)%M)))
 owner={};adj={v:set()for v in V}
 for v in V:
  for e in combinations(corners(v),2):owner.setdefault(frozenset(e),[]).append(v)
 assert all(len(z)==2 for z in owner.values())
 for a,b in owner.values():adj[a].add(b);adj[b].add(a)
 assert all(len(x)==3 for x in adj.values())
 NN={frozenset((a,b))for a in V for b in adj[a]};NNN={frozenset((a,b))for a in V for x in adj[a]for b in adj[x]if a!=b}
 cycles=set()
 for v in V:
  def dfs(path):
   if len(path)==6:
    if v in adj[path[-1]]:cycles.add(frozenset(path))
    return
   for w in adj[path[-1]]:
    if w not in path:dfs(path+[w])
  dfs([v])
 assert len(cycles)*2==len(V)
 sc=Counter(v for C in cycles for v in C);ec=Counter(e for C in cycles for e in NN if e<=C);fc=Counter(e for C in cycles for e in NNN if e<=C)
 assert set(sc.values())=={3} and set(ec)==NN and set(ec.values())=={2} and set(fc)==NNN and set(fc.values())=={1}
 for C in cycles:assert sum(e<=C for e in NN)==6 and sum(e<=C for e in NNN)==6
 print('independent honeycomb dual of triangular plaquettes',L,M,len(cycles),'site3 NN2 NNN1')
def ln_bounds(x):
 k=0
 while x>=2:x/=2;k+=1
 def t(y):
  z=(y-1)/(y+1);a=2*sum((z**(2*i+1))/F(2*i+1)for i in range(32))
  return a,a+2*z**65/(65*(1-z*z))
 a,b=t(x);c,d=t(F(2));return a+k*c,b+k*d
def trace(J,b):
 # Full 64-dimensional exact tensor-product Pauli dot, no magnetization split.
 den=2*J.denominator;Z=np.array([[1,0],[0,-1]],dtype=object);P=np.array([[0,1],[0,0]],dtype=object);M=P.T;I=np.eye(2,dtype=object)
 def op(i,j,a,c):
  x=np.array([[1]],dtype=object)
  for k in range(6):x=np.kron(x,a if i==k else c if j==k else I)
  return x
 H=np.zeros((64,64),dtype=object)
 for i in range(6):
  for j in range(i+1,6):
   d=min(j-i,6+i-j)
   if d in(1,2):H+=(den//2 if d==1 else int(den*J))*(op(i,j,Z,Z)+2*op(i,j,P,M)+2*op(i,j,M,P))
 x=F(3*6*(den//2+int(den*J)))*b/(4*den)
 A=np.eye(64,dtype=object);total=F(0)
 # Independent Taylor full trace terms; 110 terms and explicit geometric remainder
 for k in range(111):
  total+=F(int(np.trace(A)))*(-b/F(4*den))**k/F(factorial(k))
  A=A@H
 tail=64*x**111/F(factorial(111))/(1-x/F(112));return total-tail,total+tail
rows=json.loads(Path('rows.json').read_text())
for r in rows:
 J,L,U,b,A,s,T=[F(r[k])for k in('J','class_floor','U','beta','A_upper','s_upper','strict_T')]
 zl,zh=trace(J,b);Alo,Ahi=ln_bounds(zh);assert Ahi/6<=A
 assert A+b*L/3<=s and s<F(7,10) and 1-T*b/3>0 and L-T*s>U
 assert F(r['margin'])==L-T*s-U and L-(T+F(1,10**9))*s<=U
 assert zl<=F(r['Z_upper']) and zh<=F(r['Z_upper'])
 print('alternate full tensor exact trace/log bound',J,'upper',A,'T',T,'margin',L-T*s-U)
print('PASS independent geometry, full Hilbert trace and thermal inequalities')
