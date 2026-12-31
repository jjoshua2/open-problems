import os,json,hashlib,time,math,resource,shutil
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh,LinearOperator
from fractions import Fraction
t0=time.monotonic(); P=Path('proof'); D=10**12; U=-10437031412585
initial_disk=shutil.disk_usage('.').free
def sha(x):return hashlib.sha256(x).hexdigest()
def gsha(x):return hashlib.sha1(f'blob {len(x)}\0'.encode()+x).hexdigest()
def dump(name,obj): (P/name).write_text(json.dumps(obj,indent=2,default=str)+'\n')
def available():return int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))*1024
minavail=available();maxrss=0
assert minavail>=2.5*2**30 and initial_disk>=128*2**20
def guard():
 global minavail,maxrss
 minavail=min(minavail,available());maxrss=max(maxrss,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024)
 assert minavail>=2**30 and maxrss<=512*2**20 and time.monotonic()-t0<590 and shutil.disk_usage('.').free>=128*2**20
def fail(reason,**kw):
 dump('result.json',dict(status='NONWIN',reason=reason,**kw,elapsed=time.monotonic()-t0,min_available=minavail,maxrss=maxrss));print(reason,kw,flush=True);raise SystemExit(0)
assert sha(Path('DESIGN.md').read_bytes())=='4157db389ade031df60c54bc34d3dd1e160893b07fc29c6738065b81b1b02359'
expect={'source.json':'e42abdcb54ce5d181de605346083d15165b73c1d','prior-upper-result.md':'8d1c3318aeab117e9559711f16e6992bcd858017','prior-upper-peer.md':'c39dce1b95333f69ae7f906bfb65f68c84149bfc'}
b={}
for k,v in expect.items():
 a=(Path('inputs')/k).read_bytes();assert gsha(a)==v;b[k]=a
source=json.loads(b['source.json'])
assert source['model']=='HubbardHolstein' and source['boundary']=='O' and source['n_sites']==8 and source['instance_id']=='HubbardHolstein/chain_8_O_e8_U8_w0.25_g0.5'
assert source['params']==dict(t=1,U=8,w=.25,g=.5,spinless=False,N_up=4,N_dn=4)
num=-63562465369795959835972190;den=6090090453607933942362877
assert -((-num*D)//den)==U
for p in ('prior-upper-result.md','prior-upper-peer.md'):
 assert str(num).replace('-','') in b[p].decode() and str(den) in b[p].decode()
dump('binding.json',dict(reservation='4480dff340da834446430d9ba8c7fb1da7199422',audit='8bda8d1ed08b274fb604ea37a2b52c673418131cbd4e7475d2753aa6a8f6335c',source_git=expect['source.json'],prior=expect,upper_exact=[str(num),str(den)],upper_ticks=U,mu_interval=['3/2','5/2']))
# Direct signed CAR and staggered PH unitary: spin-major canonical strings.
def pop(x):return x.bit_count()
def op(x,f,t):
 if not(x>>f&1) or x>>t&1:return
 y=x^(1<<f);s=(-1)**(pop(x&((1<<f)-1))+pop(y&((1<<t)-1)))
 return y|(1<<t),s
pairs=[(a+i,a+i+1) for a in (0,8) for i in range(7)]
links=[z for x in pairs for z in (x,x[::-1])]
def mask(k):return [x for x in range(256) if pop(x)==k]
def rev(x):return int(f'{x&255:08b}'[::-1],2)|(int(f'{x>>8:08b}'[::-1],2)<<8)
# U maps signed wedge into its complement without relative sign in this convention.
PH=[];checks=0;diagchecks=0;sector_counts=[0]*17
for w in range(1<<16):
 d=pop((w&255)&(w>>8));n=pop(w);c=w^65535;nc=pop(c);dc=pop((c&255)&(c>>8))
 assert nc==16-n and dc==8-n+d
 # unshifted square constants and transformed phonon coefficient
 assert 8*(dc-d)-4*(8-n)==4*(8-n)
 sector_counts[n]+=1;diagchecks+=1
 for f,t in links:
  r=op(w,f,t)
  if r:
   s=op(c,t,f)
   assert s and s[0]==(r[0]^65535) and r[1]==s[1]==1
   checks+=1
 if w%2048==0:guard()
assert sector_counts==[math.comb(16,n) for n in range(17)]
dump('particle-hole.json',dict(total_diagonal_checks=diagchecks,total_directed_hops=checks,sector_counts=sector_counts,annihilator_wedge_phase='each eta_i*(-1)^mode_index=+1 on descending occupied modes',electron='staggered c_i->(-1)^site c_i^dagger',phonon='b_i->-b_i-4',constant='4(8-N)',identity='E(16-N)=E(N)+4(8-N)',E0_ticks=0,E16_ticks=32*D))
print('PH all words',diagchecks,checks,flush=True)
expected_dims=[1,8,64,224,784,1568,3136,3920]
expected_hops=[0,14,224,1064,4704,10584,23520,30380]
allrows=[];solver=[]
for N in range(8):
 guard()
 up=(N+1)//2;dn=N//2;words=[a|b<<8 for a in mask(up) for b in mask(dn)];ix={w:i for i,w in enumerate(words)};n=len(words)
 assert n==expected_dims[N]
 adj=[];ds=[]
 for w in words:
  ds.append(pop((w&255)&(w>>8)));row=[]
  for f,t in links:
   r=op(w,f,t)
   if r:
    assert r[1]==1 and r[0] in ix;row.append(ix[r[0]])
  assert len(set(row))==len(row);adj.append(row)
 assert sum(map(len,adj))==expected_hops[N]
 for i,row in enumerate(adj):assert all(i in adj[j] for j in row)
 re=np.array([ix[rev(w)] for w in words]);assert np.array_equal(re[re],np.arange(n))
 for i,row in enumerate(adj):assert ds[i]==ds[re[i]] and sorted(int(re[j]) for j in row)==sorted(adj[re[i]])
 matvecs=0;mvwall=0.;firstwall=None;start=time.monotonic()
 if N==0:q=[1]
 else:
  rr=[];cc=[];vv=[]
  for i,row in enumerate(adj):
   rr.extend([i]*(len(row)+1));cc.extend(row+[i]);vv.extend([-1.]*len(row)+[6.*ds[i]])
  K=csr_matrix((vv,(rr,cc)),shape=(n,n));assert (K-K.T).nnz==0
  def matvec(v):
   global matvecs,mvwall,firstwall
   guard();t=time.monotonic();a=K@v;dt=time.monotonic()-t;matvecs+=1;mvwall+=dt
   if firstwall is None:
    firstwall=dt
    forecast=(min(32,n)*250+4)*max(dt,1e-6)*2
    if forecast+30>590-(time.monotonic()-t0):fail('matvec_forecast',N=N,firstwall=dt,forecast=forecast)
   if matvecs>min(32,n)*250+4:fail('matvec_cap',N=N,matvecs=matvecs)
   return a
  opK=LinearOperator((n,n),matvec=matvec,dtype=np.dtype('float64'))
  try:
   _,v=eigsh(opK,k=1,which='SA',ncv=min(32,n),tol=1e-10,maxiter=250,v0=np.ones(n)/math.sqrt(n))
  except Exception as ex:fail('fixed_solver_failure',N=N,error=repr(ex),matvecs=matvecs)
  v=v[:,0].copy()
  if v.sum()<0:v=-v
  if not np.isfinite(v).all() or np.any(v<=0):fail('invalid_raw_positive_vector',N=N)
  root=np.minimum(np.arange(n),re);v=((v+v[re])/2)[root]
  # exactly serialized binary64 ratio ties away on scaled v/max; use exact rational ratios
  (P/f'N{N}-float.f64le.bin').write_bytes(v.astype('<f8').tobytes())
  mx=Fraction(float(v.max()));q=[]
  for x in v:
   f=Fraction(float(x))*D/mx;q.append((2*f.numerator+f.denominator)//(2*f.denominator))
  assert max(q)==D and min(q)>0 and max(q)<2**63 and all(q[i]==q[re[i]] for i in range(n))
 solver.append(dict(N=N,matvecs=matvecs,firstwall=firstwall,matvecWall=mvwall,wall=time.monotonic()-start))
 # exact λ=T+6D bound including one tick reserve (N0 exact)
 raw=[6*d*q[i]-sum(q[j] for j in adj[i]) for i,d in enumerate(ds)]
 floors=[r*D//v for r,v in zip(raw,q)]
 floor=min(floors)-(1 if N else 0);L=floor-N*D;arg=floors.index(min(floors))
 assert all(r*D-(floor*v)>0 if N else r*D-floor*v==0 for r,v in zip(raw,q))
 # worst μ=1.5, charge mirror at μ=2.5
 margin=L-U+(8-N)*3*D//2
 allrows.append(dict(N=N,up=up,dn=dn,dim=n,hops=expected_hops[N],lambda_ticks=floor,L_ticks=L,mirrorN=16-N,mirrorL_ticks=L+4*(8-N)*D,margin_ticks=margin,minimum_row=arg))
 dump(f'N{N}.json',dict(summary=allrows[-1],words=words,adj=adj,D=ds,q=[str(v) for v in q],raw=[str(v) for v in raw],floors=floors,exact_strict_reserve_ticks=(1 if N else 0)))
 print('N',N,'L',L,'margin',margin,'matvecs',matvecs,flush=True)
dump('solver.json',solver)
assert sum(x['dim'] for x in allrows)==9705 and sum(x['hops'] for x in allrows)==70490
guard()
minrow=min(allrows,key=lambda x:x['margin_ticks'])
dump('result.json',dict(status='PASS' if minrow['margin_ticks']>0 else 'NONWIN',mu=['3/2','5/2'],upper_ticks=U,allrows=allrows,min_margin=minrow,delta1_lower_ticks=2*allrows[-1]['L_ticks']+4*D-2*U,elapsed=time.monotonic()-t0,min_available=minavail,maxrss=maxrss,scope='finite grand-canonical all charges; every ground has N8 if strict'))
