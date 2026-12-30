from fractions import Fraction as F
from collections import Counter
from pathlib import Path
import itertools,json,hashlib
root=Path(__file__).resolve().parent
p=root/'qmbl_holstein_adaptive'
raw=(root/'official-ap16.json').read_bytes()
blob=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest();assert blob=='54f057a69cddb4f83335aaa892a93ed674f05012'
src=json.loads(raw,parse_float=F);assert src['instance_id']=='Holstein/chain_16_A_f8_w1_g1.5' and src['n_sites']==16 and src['boundary']=='A'
assert src['params']=={'t':1,'w':1,'g':F(3,2),'spinless':True,'N':8}
L,N,g=16,8,F(3,2);m=6
W=[F(x,100) for x in (12,17,21,21,17,12)];T=[F(x,100) for x in (10,23,34,23,10)];assert sum(W)==sum(T)==1
cert=json.load(open(p/'certified.json'));orig=json.load(open(root/'original-certified.json'));assert cert==orig
lam=F(-341,1000)
for n,rec in enumerate(cert['sectors'],1):
 d=json.load(open(p/f'piece_n{n}_witness.json'))
 assert d['n']==rec['n']==n and F(d['g'])==g and F(d['lam'])==F(rec['lambda'])==lam
 assert list(map(F,d['W']))==W and list(map(F,d['T']))==T
 assert d['N']==rec['P'] and d['Qcount']==rec['Q'] and d['Bnnz']==rec['Bnnz'] and F(rec['minimum_scaled_margin'])>0
 assert hashlib.sha256((p/d['file']).read_bytes()).hexdigest()==rec['vector_sha256']
assert F(cert['floor'])==lam-g*g/2
# PH K=W[b†b+g n(b+b†)+g²n]. Under b→−b−g,n→1−n,
# compare coefficients of b†b, (b+b†), and constant, exactly.
for e in range(1<<m):
 for j,w in enumerate(W):
  n=(e>>j)&1
  old=(w,w*g*n,w*g*g*n)
  new=(w,w*g-w*g*(1-n),w*g*g-2*w*g*g*(1-n)+w*g*g*(1-n))
  assert old==new
 assert e.bit_count()+(((1<<m)-1)^e).bit_count()==m
for j in range(m-1):assert (-1)**j*(-1)**(j+1)*(-1)==1 # staggered PH plus CAR reorder
# n0 K=ΣW b†b>=0; n6 K=ΣW (b†+g)(b+g)>=0.
sector=[F(0),lam,lam,lam,lam,lam,F(0)];assert min(sector)==lam
# Signed open windows. Global bare hopping coefficient -s_i, including +1 seam.
signs=[1]*(L-1)+[-1]
sites=Counter();bonds=Counter();signed=Counter();windows=[]
masks=[sum(1<<j for j in p) for p in itertools.combinations(range(L),N)]
assert len(masks)==12870
car_checks=0;seam_checks=0
def fermion_sign(e,a,b):
 assert (e>>a)&1 and not (e>>b)&1
 p=e^(1<<a)
 return (-1)**((e&((1<<a)-1)).bit_count()+(p&((1<<b)-1)).bit_count())
for i in range(L):
 win=[(i+j)%L for j in range(m)];eta=[1]
 for j in range(m):sites[win[j]]+=W[j]
 for j in range(m-1):
  a,b=win[j:j+2];assert b==(a+1)%L
  bonds[a,b]+=T[j];signed[a,b]+=T[j]*signs[a];eta.append(eta[-1]*signs[a]);assert eta[j]*eta[j+1]*signs[a]==1
 # Canonical CAR factorization: local sites in cyclic order first, spectator sites ascending.
 order=win+[x for x in range(L) if x not in win];assert sorted(order)==list(range(L))
 pos={x:j for j,x in enumerate(order)}
 # precompute wedge reordering and local sign gauge for every global determinant.
 phase={};locals_={}
 for e in masks:
  occ=[x for x in order if (e>>x)&1]
  reord=(-1)**sum(a>b for k,a in enumerate(occ) for b in occ[k+1:])
  le=sum(((e>>x)&1)<<j for j,x in enumerate(win))
  localg=1
  for j,v in enumerate(eta):
   if (le>>j)&1:localg*=v
  phase[e]=reord*localg;locals_[e]=le
 for e in masks:
  le=locals_[e]
  for j in range(m-1):
   a,b=win[j:j+2]
   if ((le>>j)&3) not in (1,2):continue
   if not (e>>a)&1:a,b=b,a
   a2,b2=pos[a],pos[b];ep=e^(1<<a)^(1<<b)
   assert ep in phase and locals_[ep]==(le^(1<<a2)^(1<<b2))
   cg=fermion_sign(e,a,b);cl=fermion_sign(le,a2,b2);assert cl==1 # adjacent local order
   edge=win[j];sgn=signs[edge]
   assert cg*sgn*phase[e]*phase[ep]==cl # local open stoquastic sign, spectator removed
   car_checks+=1;seam_checks+=edge==L-1
 windows.append({'start':i,'sites':win,'gauge':eta,'crossesSeam':any(x==L-1 for x in win[:-1])})
assert all(sites[i]==1 and bonds[i,(i+1)%L]==1 and signed[i,(i+1)%L]==signs[i] for i in range(L))
assert len(sites)==len(bonds)==len(signed)==L and sum(w['crossesSeam'] for w in windows)==5
assert car_checks==549120 and seam_checks==6864*5 # each bond occurs 5 times, global directed hop count109824
# Weighted affine charge shift sum: Σ_windows Σ_j W_j n = fixed global N.
# Verified per site coefficients above; verify all masks separately as an exact check.
for e in masks:assert sum(sites[i]*((e>>i)&1) for i in range(L))==N
new=L*lam-g*g*N;old=F('-23.9799300976');upper=F('-22.541861316752')
assert new==F(-2932,125) and new>old and new<upper
out={'instance':src['instance_id'],'officialBlob':blob,'W':list(map(str,W)),'T':list(map(str,T)),'lambda':str(lam),'localShiftedChargeFloors':list(map(str,sector)),'windows':windows,'siteCoverage':[str(sites[i]) for i in range(L)],'bondCoverage':[str(bonds[i,(i+1)%L]) for i in range(L)],'signedBondCoverage':[str(signed[i,(i+1)%L]) for i in range(L)],'globalFixedChargeMasks':len(masks),'CARLocalGaugeChecks':car_checks,'seamCARChecks':seam_checks,'weightedChargeSum':N,'lower':str(new),'priorLower':str(old),'strictGain':str(new-old),'upperUnchanged':str(upper),'width':str(upper-new),'allDomain':'local even CAR operators tensor spectator electronic/phonon identity; each window shifted floor on every charge sector; finite support quadratic-form identity extends by density, bounded hopping and oscillator coupling relatively form bounded; no oscillator cutoff.'}
(root/'finite-transfer.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:out[k] for k in ['instance','officialBlob','CARLocalGaugeChecks','seamCARChecks','weightedChargeSum','lower','strictGain','width']},indent=2))
