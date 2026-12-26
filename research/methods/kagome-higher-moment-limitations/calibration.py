from fractions import Fraction as F
from math import factorial
from itertools import product
import numpy as np
from spectral_kernel import SpinGraph,Mode,moment_cap
from prior_geometry import root3
N=6;g=SpinGraph(N,tuple((min(i,(i+1)%N),max(i,(i+1)%N),F(1))for i in range(N)))
modes={'three_color':root3(i%3 for i in range(N)),'alternating_two_color':root3(i%2 for i in range(N))}
def literal_h4():
 A=np.zeros((1<<N,1<<N),dtype=object)
 for t in range(1<<N):
  for i,j,w in g.edges:
   a,b=1-2*(t>>i&1),1-2*(t>>j&1)
   A[t,t]+=a*b
   if a!=b:A[t^(1<<i)^(1<<j),t]+=2
 return A
def current_real(v):
 A=np.zeros((1<<N,1<<N),dtype=object)
 for t in range(1<<N):
  for i,j,w in g.edges:
   a,b=1-2*(t>>i&1),1-2*(t>>j&1)
   if a!=b:A[t^(1<<i)^(1<<j),t]+=(v[i]-v[j])*(a-b)
 return A
H=literal_h4()
def moment(m):
 C,R=[current_real(v)for sc,v in m.components]
 return C@C@H+H@C@C-2*C@H@C+3*(R@R@H+H@R@R-2*R@H@R)
Ds=[moment(m)for m in modes.values()];D=Ds[0]-Ds[1];den=256*N
# exact literal moments independent of Pauli expansion
for i,m in enumerate(modes.values()):
 r,w=moment_cap(g,m,True);assert r['den']==den
 A=np.zeros((1<<N,1<<N),dtype=object)
 for p,c in w.items():
  for t in range(1<<N):
   s=t;ph=0
   for j,k in p:
    b=t>>j&1
    if k==3:ph+=2*b
    else:
     s^=1<<j
     if k==2:ph+=1+2*b
   assert ph%2==0;A[s,t]+=c*(-1 if ph%4==2 else 1)
 assert np.array_equal(A,Ds[i])
# direct exact Taylor traces up to 40; |H_phys|<=4.5 and e^4.5<3^5.
M=np.eye(1<<N,dtype=object);coeff=[];z=[]
for k in range(41):
 coeff.append(F(int(np.trace(D@M)),den*(1<<N)*4**k))
 z.append(F(int(np.trace(M)),(1<<N)*4**k))
 M=M@H
bound=F(max(sum(abs(x)for x in row)for row in D),den)
print('off-list ring6 literal moment difference norm bound',bound,'first coefficients',[(i,str(x))for i,x in enumerate(coeff[:10])],flush=True)
results=[]
for beta in [F(1,4),F(1,2),F(1)]:
 a=sum(x*(-beta)**k/F(factorial(k))for k,x in enumerate(coeff));b=sum(x*(-beta)**k/F(factorial(k))for k,x in enumerate(z))
 rem=3**5*(beta*F(9,2))**41/F(factorial(41))
 assert b-rem>0
 low=(a-bound*rem)/(b+rem)if a-bound*rem>=0 else (a-bound*rem)/(b-rem)
 high=(a+bound*rem)/(b-rem)if a+bound*rem>=0 else (a+bound*rem)/(b+rem)
 assert low*high>0
 results.append({'beta':str(beta),'L':str(low),'U':str(high),'sign':'three<alternating'if high<0 else 'three>alternating'})
 print('off-list ring6 beta',str(beta),'third moment difference interval',float(low),float(high),'direction','three>alternating'if low>0 else 'three<alternating',flush=True)

import json
json.dump({'N':N,'bound':str(bound),'trace_coefficients':list(map(str,coeff)),'Z_trace_coefficients':list(map(str,z)),'results':results},open('calibration_results.json','w'),indent=2)
