import math
from fractions import Fraction as Q
import numpy as np
from scipy.linalg import eigh
from pathlib import Path
N=14;rs=.8;L=(4*math.pi*N/3)**(1/3)*rs
def load(p):
 rows=open(p).read().splitlines();dim,z,t=map(int,rows[0].split());return dim,z,t,{int(a):int(b) for a,b in (l.split() for l in rows[1:])}
rows=[load('contract'+str(i)+'.txt') for i in range(6)]
prev=load('contraction_base_ref.txt');assert rows[0][1:]==prev[1:]
pairs=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
base=rows[0][1];A=np.zeros((3,3));B=np.zeros((3,3))
for (i,j),(_,z,t,v) in zip(pairs,rows):
 E=2*math.pi**2/L**2*t+sum(x/s for s,x in v.items())/(math.pi*L)
 A[i,j]=A[j,i]=E/base/(1 if i==j else 2)
 B[i,j]=B[j,i]=z/base/(1 if i==j else 2)
e,v=eigh(A,B);a=v[:,0]/v[0,0];u=[Q(1)]+[Q(round(x*10**8),10**8) for x in a[1:]]
print('norm ratios',B.diagonal(),'alpha',a,'exact rational',list(map(str,u)))
def val(x):
 x=np.array(x);return x@A@x/(x@B@x)/N-2.837297479480619/(2*L)
print('base',val([1,0,0]),'doubles-only',val([1,float(u[1]),0]),'all',val(list(map(float,u))))
den=math.lcm(*(x.denominator for x in u));w=[int(x*den) for x in u]
z=t=0;V={}
for (i,j),(_,zi,ti,vi) in zip(pairs,rows):
 q=w[i]*w[j];z+=q*zi;t+=q*ti
 for s,x in vi.items():V[s]=V.get(s,0)+q*x
Path('combined_rs0.8.txt').write_text(f'{rows[0][0]} {z} {t}\n'+''.join(f'{s} {V[s]}\n' for s in sorted(V) if V[s]))
Path('alpha.txt').write_text(' '.join(map(str,u))+'\n')
