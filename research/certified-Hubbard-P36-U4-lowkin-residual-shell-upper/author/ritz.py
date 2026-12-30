from pathlib import Path
from fractions import Fraction as F
import numpy as np,json,time,resource,hashlib,sys
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
N=[int(x) for x in Path('projected-N.tsv').read_text().splitlines()]
T=[list(map(int,line.split())) for line in Path('projected-T.tsv').read_text().splitlines()]
G=len(N)
assert 2<=G<=17 and all(a>0 for a in N) and len(T)==G and all(len(x)==G for x in T)
assert all(T[i][j]==T[j][i] for i in range(G) for j in range(G))
assert N[0]==394088392009113876764426589 and T[0][0]==-378053260676484332109954601764
mode=sys.argv[1]
if mode=='propose':
 norm=np.sqrt(np.asarray(N,dtype=np.float64));A=np.zeros((G,G),dtype=np.float64)
 for i in range(G):
  for j in range(i,G):A[i,j]=A[j,i]=float(T[i][j])/(36.*norm[i]*norm[j])
 assert np.all(np.isfinite(A)) and np.array_equal(A,A.T)
 eig,v=np.linalg.eigh(A)
 assert np.all(np.isfinite(eig)) and np.all(np.isfinite(v))
 c=v[:,0].copy();a=c/norm;imax=int(np.argmax(np.abs(a)))
 if a[imax]<0:c=-c;a=-a
 assert np.all(np.isfinite(a)) and max(map(abs,a))>0
 np.savez('ritz-native.npz',lowest=eig[0],v=c,a=a)
 m=max(abs(F.from_float(float(x))) for x in a);s=[]
 for x in a:
  f=F.from_float(float(x))*(2**40)/m;g=abs(f);k,r=divmod(g.numerator,g.denominator)
  if 2*r>=g.denominator:k+=1
  s.append(k if f>=0 else -k)
 assert len(s)==G and max(map(abs,s))==2**40
 Path('scalar-q.txt').write_text('\n'.join(map(str,s))+'\n')
 print('sole proposal frozen; no score')
elif mode=='score':
 s=list(map(int,Path('scalar-q.txt').read_text().split()));assert len(s)==G and max(map(abs,s))==2**40
 NN=sum(x*x*n for x,n in zip(s,N));HH=sum(s[i]*T[i][j]*s[j] for i in range(G) for j in range(G));assert NN>0
 E=F(HH,36*NN);z=E*10**10;k=-((-z.numerator)//z.denominator);upper=F(k,10**10)
 assert E<=upper and upper-E<F(1,10**10)
 parent=F(json.loads(Path('parent-exact.json').read_text())['raw_total'])
 assert parent==F('-31504438389707027675829550147/1182265176027341630293279767')
 lower=F('-31.791384');assert E>=lower
 res=dict(groups=G,native_sha=sha('ritz-native.npz'),scalar_q_sha=sha('scalar-q.txt'),N=str(NN),H36=str(HH),raw_total=str(E),raw_display=float(E),outward_total=str(upper),outward_display=f'{k/10**10:.10f}',parent_raw=str(parent),improvement_parent=str(parent-E),improvement_display=float(parent-E),strictly_better=E<parent,material_gate='-55/2',material_pass=E<=F('-27.5'),stretch_gate='-28',stretch_pass=E<=F('-28'),known_lower=str(lower),width_outward=str(upper-lower))
 Path('exact-receipt.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
else:raise ValueError(mode)
