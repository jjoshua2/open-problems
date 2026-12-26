from fractions import Fraction as F
from itertools import product
from math import ceil,floor
import json
# Exact rational matrix arithmetic for the local decomposable witness.
def outer(v):return [[x*y for y in v]for x in v]
def add(*A):return [[sum(B[i][j]for B in A)for j in range(4)]for i in range(4)]
def scale(A,s):return [[s*x for x in r]for r in A]
def pt(A):return [[A[2*(i//2)+(j%2)][2*(j//2)+(i%2)]for j in range(4)]for i in range(4)]
def kron(A,B):return [[A[i//2][j//2]*B[i%2][j%2]for j in range(4)]for i in range(4)]
X=[[0,1],[1,0]];Z=[[1,0],[0,-1]];I2=[[1,0],[0,1]];I=kron(I2,I2)
def witness(a):
 B=add(scale(kron(X,X),-1),scale(kron(Z,I2),-a),scale(kron(I2,Z),-a))
 W=add(scale(I,1+a*a),B)
 v=[(1-a)/2,0,0,-(1+a)/2];s=[0,1,-1,0] # s here unnormalized, s_norm=s/sqrt2
 P=add(scale(outer(v),4),outer(s))
 Q=scale(outer(s),a*a)
 assert W==add(P,pt(Q))
 assert sum(Q[i][i]for i in range(4))==2*a*a
 # Q^2=(2a²)Q exact, rank1 PSD, norm 2a².
 assert [[sum(Q[i][k]*Q[k][j]for k in range(4))for j in range(4)]for i in range(4)]==scale(Q,2*a*a)
 assert W[0][0]==(1-a)**2 and W[3][3]==(1+a)**2
 # Negative control: witness is nonnegative on maximally mixed state and |00>, and on some entangled states.
 assert sum(W[i][i]for i in range(4))/4==1+a*a
 assert (W[0][0]+W[3][3]+2*W[0][3])/2==a*a
 return W
# ln2=2 arctanh(1/3), directed tail.
x=F(1,3);s=2*sum(x**(2*i+1)/(2*i+1)for i in range(10))
tail=2*x**21/F(21)/(1-x*x)
ln=F(693148,1000000);assert s<ln and s+tail<ln
cases=[
 dict(id='TFIsing/square_inf_3.04438',h='152219/50000',U='-2018575597/625000000',N=1,b=2,scope='TDL-compatible-density'),
 dict(id='TFIsing/square_256_P_3.05',h='61/20',U='-323491414977/100000000000',N=256,b=512,scope='finite-P'),
 dict(id='TFIsing/square_64_O_3',h='3',U='-316260338897/100000000000',N=64,b=112,scope='finite-O')]
rows=[]
for z in cases:
 N=z['N'];b=z['b'];h=F(z['h']);U=F(z['U']);a=h/4;assert a>0
 W=witness(a)
 if z['scope']=='finite-P':
  L=isqrtN=int(N**.5);assert L*L==N
  edges={tuple(sorted(((x,y),((x+dx)%L,(y+dy)%L))))for x,y in product(range(L),repeat=2)for dx,dy in[(1,0),(0,1)]}
  assert len(edges)==b
 if z['scope']=='finite-O':
  L=int(N**.5);assert L*L==N
  edges={tuple(sorted(((x,y),(x+dx,y+dy))))for x,y in product(range(L),repeat=2)for dx,dy in[(1,0),(0,1)]if x+dx<L and y+dy<L}
  assert len(edges)==b
 # S/N <= ln upper; exact sufficient positivity threshold (not actual thermal boundary).
 Tc=-(F(b,N)*(1+a*a)+U+F(a*(4*N-2*b),N))/ln
 assert Tc>0
 for T in map(F,['0','0.05','0.10']):
  UB=F(N,b)*(U+ln*T)+F(a*(4*N-2*b),b)
  # Tr W rho <= 1+a²+UB, then negativity≥max(0,-upper/(2a²)).
  raw=-(1+a*a+UB)/(2*a*a);val=max(F(0),raw);directed=floor(val*10**6)
  min_count=ceil(2*b*val)if z['scope']!='TDL-compatible-density' else None
  row=dict(**z,a=str(a),T=str(T),Wupper=str(1+a*a+UB),raw_N=str(raw),mean_N=str(val),floor_1e6=directed,min_entangled_bonds=min_count,positivity_below_T=str(Tc),Tc_down6=floor(Tc*10**6))
  rows.append(row);print(z['id'],T,directed,min_count,float(Tc),flush=True)
assert [r['floor_1e6']for r in rows]==[30724,15766,809,31003,16100,1198,27036,9432,0]
print('RESULT '+json.dumps(rows,separators=(',',':')))
