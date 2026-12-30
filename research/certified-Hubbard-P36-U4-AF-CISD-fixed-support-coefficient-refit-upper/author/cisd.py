from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import json,sys,time,os,math
from datetime import datetime,timezone
start=time.monotonic()
P=Path('../p36_u4_af_residual');Q=Path('../p36_u4_af_group')
Z=(0,0)
def log(*x):print(*x,'elapsed',time.monotonic()-start,flush=True)
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1])
def conj(a):return(a[0]+a[1],-a[1])
def sc(a,x):return(a[0]*x,a[1]*x)
def real(a):assert a[1]==0;return a[0]
def qclass(x,y):return min((x%6,y%6),((x+3)%6,(y+3)%6))
def put(out,ij,v):
 if v!=Z:out[ij]=add(out.get(ij,Z),v)
def left(A,C):
 out={}
 for (i,j),x in C.items():
  for k,a in A[i].items():put(out,(k,j),mul(a,x))
 return out
def right(B,C):
 out={}
 for (i,j),x in C.items():
  for k,b in B[j].items():put(out,(i,k),mul(x,b))
 return out
def dot(A,B):
 if len(A)>len(B):return conj(dot(B,A))
 s=Z
 for ij,a in A.items():
  b=B.get(ij,Z)
  if b!=Z:s=add(s,mul(conj(a),b))
 return s
def data():
 old=json.loads((P/'moments.json').read_text());M=int(old['M']);mu=F(old['mu'])
 G=[];mom=[]
 for line in (P/'metric.tsv').read_text().splitlines():
  k,i,a,x,y,g=map(int,line.split());assert k==len(G) and g>0
  G.append(g);mom.append((x,y))
 assert len(G)==325 and G[0]==1 and mom[0]==(0,0)
 assert Counter(mom[1:])=={qclass(x,y):18 for x in range(6) for y in range(6)}
 allowed=sorted((i,j) for i in range(325) for j in range(325) if qclass(mom[i][0]+mom[j][0],mom[i][1]+mom[j][1])==(0,0))
 assert len(allowed)==5869
 seen={(0,0)}
 for l in (P/'residual.tsv').read_text().splitlines():
  i,j,a,b=map(int,l.split());assert (i,j) not in seen and b==0;seen.add((i,j))
 assert seen==set(allowed)
 B={}
 for line in (P/'matrices.tsv').read_text().splitlines():
  name,i,j,a,b=line.split();i,j,a,b=map(int,(i,j,a,b))
  mat=B.setdefault(name,[{} for _ in range(325)]);assert i not in mat[j];mat[j][i]=(a,b)
 assert set(B)=={'K_up','K_dn','A_1_0_0','A_-1_0_0','A_1_1_0','A_-1_1_0'}
 for A in B.values():
  for j,col in enumerate(A):
   for i,x in col.items():assert A[i].get(j,Z)==conj(x)
 return old,mu,G,allowed,B
def exact_contract(C,G,B,old):
 GR={ij:sc(v,G[ij[1]]) for ij,v in C.items()};GL={ij:sc(v,G[ij[0]]) for ij,v in C.items()}
 N=sum(v[0]**2*G[i]*G[j] for (i,j),v in C.items());assert N>0 and all(v[1]==0 for v in C.values())
 ku=real(dot(left(B['K_up'],C),GR));kd=real(dot(GL,right(B['K_dn'],C)))
 W=F(ku+kd);terms={'K_up':str(ku),'K_dn':str(kd)}
 for x in (0,1):
  r=(x,0);Y=left(B[f'A_1_{x}_0'],C);ZZ=right(B[f'A_-1_{x}_0'],C)
  aa=real(dot(Y,ZZ));ag=real(dot(Y,GR));ga=real(dot(GL,ZZ))
  terms[f'AaAb_{r}']=str(aa);terms[f'AaG_{r}']=str(ag);terms[f'GAb_{r}']=str(ga)
  W+=18*4*(F(aa,36**2)+F(old['n0'][str((-1,r))])*F(ag,36)+F(old['n0'][str((1,r))])*F(ga,36))
  del Y,ZZ
 return N,W,terms
def prepare():
 old,mu,G,allowed,B=data()
 gc=json.loads((Q/'scalar.json').read_text());assert gc['active']==list(range(8))
 z={}
 for line in (Q/'groups.tsv').read_text().splitlines():
  g,i,j,a,b=map(int,line.split());assert b==0 and (i,j) not in z
  z[i,j]=gc['q'][g]*(1<<gc['scale_exponents'][g])*a
 assert set(z)==set(allowed)
 g=[G[i]*G[j] for i,j in allowed];gmax=max(g)
 exps=[]
 for n in g:
  e=0
  while (n<<(2*e))<gmax:e+=1
  assert gmax<=n*(1<<(2*e))<4*gmax and (e==0 or n*(1<<(2*(e-1)))<gmax)
  exps.append(e)
 # Independent-in-author physical warm control; no optimizer yet.
 C={ij:(v,0) for ij,v in z.items() if v}
 NN,W,terms=exact_contract(C,G,B,old);warm=mu+W/NN
 prev=json.loads((Q/'exact.json').read_text());assert warm==F(prev['raw_total']) and NN==int(prev['N']) and W==F(prev['centered_H'])
 Path('support.tsv').write_text('\n'.join('\t'.join(map(str,(k,i,j,g[k],exps[k],z[i,j]))) for k,(i,j) in enumerate(allowed))+'\n')
 Path('warm-control.json').write_text(json.dumps(dict(N=str(NN),W=str(W),raw_total=str(warm),terms=terms,gmax=str(gmax),scale_min=min(exps),scale_max=max(exps),count=len(allowed)),indent=2)+'\n')
 log('warm exact group control match; support',len(allowed),'dyadic exps',min(exps),max(exps))
def solve():
 import numpy as np
 from scipy.sparse import csr_matrix
 from scipy.sparse.linalg import LinearOperator,eigsh
 old,mu,G,allowed,B=data()
 rows=[tuple(map(int,l.split())) for l in Path('support.tsv').read_text().splitlines()]
 assert len(rows)==len(allowed)
 gs=[];es=[];warm=[]
 for row,pair in zip(rows,allowed):
  k,i,j,g,e,z=row;assert k==len(gs) and pair==(i,j) and g==G[i]*G[j]
  gs.append(g);es.append(e);warm.append(F(z,1<<e))
 gmax=max(gs);ntilde=np.array([float(F(g*(1<<(2*e)),gmax)) for g,e in zip(gs,es)])
 assert np.all((ntilde>=1)&(ntilde<=4))
 wmax=max(map(abs,warm));assert wmax>0
 v0=np.array([float(x/wmax) for x in warm])*np.sqrt(ntilde);v0/=np.linalg.norm(v0)
 assert np.all(np.isfinite(v0)) and np.linalg.norm(v0)>0
 np.save('warm-v0.npy',v0)
 sq=np.sqrt(np.array(G,dtype=np.float64))
 mat={}
 for name,A in B.items():
  rr=[];cc=[];vv=[]
  for j,col in enumerate(A):
   for i,(a,b) in col.items():
    rr.append(i);cc.append(j);vv.append(complex(float(a)+0.5*float(b),math.sqrt(3)/2*float(b))/(sq[i]*sq[j]))
  X=csr_matrix((vv,(rr,cc)),shape=(325,325));d=X-X.getH()
  assert np.all(np.isfinite(X.data)) and (not d.nnz or max(abs(d.data))<=1e-12*max(1.,max(abs(X.data))))
  mat[name]=X
 ii=np.array([i for i,j in allowed]);jj=np.array([j for i,j in allowed])
 n0={k:float(F(v)) for k,v in old['n0'].items()}
 nr=0;max_imag=0.
 def mv(x):
  nonlocal nr,max_imag
  C=np.zeros((325,325),dtype=np.complex128);C[ii,jj]=x
  Y=mat['K_up']@C+(mat['K_dn']@C.T).T
  for r in (0,1):
   A=mat[f'A_1_{r}_0'];B=mat[f'A_-1_{r}_0']
   L=A@C;R=(B@C.T).T
   Y+=18*4*((B@L.T).T/(36**2)+n0[str((-1,(r,0)))]*L/36+n0[str((1,(r,0)))]*R/36)
  y=Y[ii,jj];im=float(max(abs(y.imag)));mx=float(max(abs(y.real)))
  assert np.all(np.isfinite(y)) and im<=1e-10*max(1.,mx)
  max_imag=max(max_imag,im);nr+=1
  return y.real.copy()
 A=LinearOperator((len(gs),len(gs)),matvec=mv,dtype=np.float64)
 t=time.monotonic();y=A@v0;dt=time.monotonic()-t
 forecast=dt*40*251
 remaining=float(os.environ['DEADLINE_MONOTONIC'])-time.monotonic()
 cutoff=datetime(2026,12,30,18,23,tzinfo=timezone.utc)
 until=(cutoff-datetime.now(timezone.utc)).total_seconds()
 log('preflight seconds',dt,'worst forecast',forecast,'remaining author',remaining,'until cutoff',until)
 # Leave 90s author reserve and 300s independent+publication after forecast.
 assert forecast<remaining-90 and forecast+300<until
 # Sole solve. ArpackNoConvergence propagates, no partial vectors consumed.
 w,v=eigsh(A,k=1,which='SA',ncv=40,maxiter=250,tol=1e-10,v0=v0)
 assert w.shape==(1,) and v.shape==(len(gs),1) and np.all(np.isfinite(v)) and np.isfinite(w[0])
 c=v[:,0].copy();a=c/np.sqrt(ntilde);imax=int(np.argmax(np.abs(a)))
 if a[imax]<0:a=-a;c=-c
 assert a[imax]>0 and np.all(np.isfinite(a))
 md=F.from_float(float(a[imax]));q=[]
 for xx in a:
  z=F.from_float(float(xx))*2**40/md;t=abs(z);k,r=divmod(t.numerator,t.denominator)
  if 2*r>=t.denominator:k+=1
  q.append(k if z>=0 else -k)
 assert max(map(abs,q))==2**40
 np.savez('native.npz',v=c,a=a,lowest=w[0],max_index=imax)
 Path('q.txt').write_text('\n'.join(map(str,q))+'\n')
 Path('solve-receipt.json').write_text(json.dumps(dict(k=1,ncv=40,maxiter=250,tol=1e-10,matvecs=nr,preflight_seconds=dt,worst_forecast=forecast,cutoff_seconds=until,max_imag_leakage=max_imag,max_index=imax,elapsed=time.monotonic()-start),indent=2)+'\n')
 log('sole converged candidate; q frozen no exact final score')
def score():
 old,mu,G,allowed,B=data()
 rows=[tuple(map(int,l.split())) for l in Path('support.tsv').read_text().splitlines()]
 q=list(map(int,Path('q.txt').read_text().splitlines()));assert len(q)==len(rows)==len(allowed)==5869 and max(map(abs,q))==2**40
 C={}
 for i,((k,u,d,g,e,z),qi,ij) in enumerate(zip(rows,q,allowed)):
  assert k==i and ij==(u,d) and g==G[u]*G[d]
  if qi:C[u,d]=(qi*(1<<e),0)
 N,W,terms=exact_contract(C,G,B,old);E=mu+W/N
 t=E*10**10;k=-((-t.numerator)//t.denominator);U=F(k,10**10)
 assert E<=U and U-E<F(1,10**10) and E>=F('-31.791384')
 parent=F(json.loads((Q/'exact.json').read_text())['raw_total'])
 out=dict(N=str(N),W=str(W),terms=terms,raw_total=str(E),outward_total=str(U),outward_display=f'{k/10**10:.10f}',raw_display=float(E),parent_raw=str(parent),improvement=str(parent-E),improvement_display=float(parent-E),material_gate='-599/20',material_pass=E<=F('-29.95'),stretch_gate='-301/10',stretch_pass=E<=F('-30.1'),known_lower='-31.791384',width=str(U-F('-31.791384')),nonzero=len(C))
 Path('exact.json').write_text(json.dumps(out,indent=2)+'\n');log('exact final',out['outward_display'],'gain',out['improvement_display'],'material',out['material_pass'],'stretch',out['stretch_pass'])
mode=sys.argv[1]
if mode=='prepare':prepare()
elif mode=='solve':solve()
elif mode=='score':score()
else:raise ValueError(mode)
