import math,sys
from fractions import Fraction as Q
import numpy as np
from scipy.linalg import eigh
from pathlib import Path
N=14;rs=.8;L=(4*math.pi*N/3)**(1/3)*rs
def load(p):
 rows=open(p).read().splitlines();dim,z,t=map(int,rows[0].split());v={int(a):int(b) for a,b in (l.split() for l in rows[1:])};return dim,z,t,v
rows=[load('contract'+str(i)+'.txt') for i in range(3)]
prev=load('contraction_base_ref.txt')
assert rows[0][1:]==prev[1:]
D,z0,T0,V0=rows[0];_,z1,T1,V1=rows[1];_,z2,T2,V2=rows[2];assert z1==T1==0 and z2>0
E=[2*math.pi**2/L**2*t+sum(v/s for s,v in vs.items())/(math.pi*L) for _,z,t,vs in rows]
e,v=eigh(np.array([[E[0],E[1]/2],[E[1]/2,E[2]]])/z0,np.diag([1,z2/z0]));alpha=v[1,0]/v[0,0]
a=Q(round(alpha*10**8),10**8);print('norm ratio',z2/z0,'alpha',alpha,'exact rational',a, 'perturbative predicted',L/(2*math.pi**3))
val=lambda x:(E[0]+x*E[1]+x*x*E[2])/(z0+x*x*z2)/N-2.837297479480619/(2*L)
print('base',val(0),'new',val(float(a)),'gain',val(0)-val(float(a)))
m,n=a.numerator,a.denominator
d,z,t=D,n*n*z0+m*m*z2,n*n*T0+m*m*T2
v={s:n*n*V0.get(s,0)+n*m*V1.get(s,0)+m*m*V2.get(s,0) for s in set(V0)|set(V1)|set(V2)}
Path('combined_rs0.8.txt').write_text(f'{d} {z} {t}\n'+''.join(f'{s} {v[s]}\n' for s in sorted(v) if v[s]))
Path('alpha.txt').write_text(str(a)+'\n')
