from pathlib import Path
from fractions import Fraction as Q
from itertools import product,combinations
from collections import Counter
import hashlib,json

def raw(fname):return Path(fname).read_bytes()
def sha(fname):return hashlib.sha256(raw(fname)).hexdigest()
def git(fname):
 b=raw(fname);return hashlib.sha1(('blob %d\0'%len(b)).encode()+b).hexdigest()
pins={'source.json':'4aa8e696e8a38f8e4ed28d0e0852dbd0768910cd','parent-source.json':'07bb48778178f2e98e6655c3d8d95fc8163dd750','parent-author-result.json':'b62ac0bd397b906ae12c4e7fc5797c83253d83c4','parent-peer-result.json':'c075bc1eb33bdae2df94da5e24488b88b92c37d8'}
assert all(git(k)==v for k,v in pins.items())
assert sha('parent-peer-FINAL.sha256')=='8a3f1e4c9722399fa9925c129b11a71e96215630d6cc4e571ac442f65386557d'
assert sha('parent-author-FINAL.sha256')=='c8006f6726ab9cfb1edffc5f2e7f5ffdf8b86c993251ee0e96634c684d31ada9'
s=json.loads(raw('source.json')); parent=json.loads(raw('parent-source.json'))
assert s['instance_id']=='Hubbard/square_256_PA_107_8_t12_UV1V2' and parent['instance_id']=='Hubbard/square_256_PA_107_8_t12'
assert s['model']==parent['model']=='Hubbard' and s['boundary']==parent['boundary']=='PA' and s['n_sites']==parent['n_sites']==256
assert s['params']==dict(Nf=107,U=8,t1=1,t2=-.25,V1=1,V2=.5)
assert parent['params']=={k:v for k,v in s['params'].items() if k not in ('V1','V2')}
spec=s['corrections'][0]['conversion']; assert 'total densities' in spec and 'each bond once' in spec and 'n_i = n_i,up + n_i,dn' in spec
a=json.loads(raw('parent-author-result.json')); p=json.loads(raw('parent-peer-result.json'))
assert a['verdict']=='PASS' and p['primary_pass'] and p['source']==pins['parent-source.json'] and a['git_pins']['source.json']==pins['parent-source.json']
L=Q(a['lower_total']); F=Q(p['free_lower']); G=Q(p['free_upper'])
assert L==Q(p['lower_total'])==256*Q(a['lower_per_site'])==256*Q(p['lower_per_site'])
assert (F,G)==tuple(256*Q(x) for x in a['free_control_per_site'])
assert 0<=G-F<Q(256,10**12) and (L-G)/256==Q(a['conservative_gain_per_site'])>=Q(1,20)
# Exact graph independent constructions
S=range(256); nn=set(); nnn=set(); signed={}
for i in S:
 x,y=divmod(i,16)
 for dx,dy in ((1,0),(0,1),(1,1),(1,-1)):
  j=16*((x+dx)%16)+(y+dy)%16; b=tuple(sorted((i,j)))
  assert b not in signed
  kind=abs(dx)+abs(dy); signed[b]=(kind,-1 if not 0<=y+dy<16 else 1)
  (nn if kind==1 else nnn).add(b)
other={}
for i,j in combinations(S,2):
 x,y=divmod(i,16); X,Y=divmod(j,16)
 dx=(X-x+8)%16-8;dy=(Y-y+8)%16-8
 if max(abs(dx),abs(dy))==1: other[i,j]=(abs(dx)+abs(dy),-1 if dy!=Y-y else 1)
assert signed==other and len(nn)==len(nnn)==512 and not nn&nnn
assert Counter(signed.values())=={(1,1):496,(1,-1):16,(2,1):480,(2,-1):32}
for i in S: assert sum(i in b for b in nn)==sum(i in b for b in nnn)==4
plaquettes=set(); sites=Counter(); edges=Counter()
for x,y in product(range(16),repeat=2):
 corners=tuple(sorted(16*((x+dx)%16)+(y+dy)%16 for dx,dy in product((0,1),repeat=2)))
 assert len(set(corners))==4 and corners not in plaquettes
 plaquettes.add(corners);sites.update(corners);edges.update(combinations(corners,2))
assert len(plaquettes)==256 and sum(sites.values())==1024 and sites==dict.fromkeys(S,4)
assert edges=={**dict.fromkeys(nn,2),**dict.fromkeys(nnn,1)} and sum(edges.values())==1536
# All local spin-occupation patterns four possibilities per corner. Order 00,01,10,11.
for occupations in product(range(4),repeat=4):
 n=[o.bit_count() for o in occupations]; d=[int(o==3) for o in occupations]
 assert all(ni*ni==ni+2*di for ni,di in zip(n,d))
 qp=sum(n)
 pairhalf=Q(sum(n[i]*n[j] for i,j in combinations(range(4),2)),2)
 assert pairhalf==Q(qp*qp-sum(ni*ni for ni in n),4)
 assert qp*qp>=7*qp-12 and ((qp*qp==7*qp-12)==(qp in (3,4)))
# Three negative convention controls against physical local pair sum and exact formula.
def half(n):return Q(sum(n[i]*n[j] for i,j in combinations(range(4),2)),2)
assert half([1,1,0,0])==Q(1,2) # opposite-spin neighbors: same-spin-only 0
assert half([0,0,0,0])==0 and half([-1,-1,-1,-1])==3 # shifted densities wrong
assert half([1,0,0,1])==Q(1,2) and 2*half([1,0,0,1])==1 # diagonal double counting wrong
# Fixed clipped lower theorem. Exact per-site directed rounding.
Nup=Ndn=s['params']['Nf']; N=Nup+Ndn; Ns=s['n_sites']; dmax=min(Nup,Ndn)
C=6*N-3*Ns
cross=(L-F)/8; ds=max(Q(0),min(Q(dmax),cross))
low=C+max(L-2*ds,F+6*ds)
convex=C+Q(3,4)*L+Q(1,4)*F
assert low>=convex and low<=C+max(L,F) and low<=C+max(L-2*dmax,F+6*dmax)
if ds==0:assert cross<=0 and F>=L
elif ds==dmax:assert cross>=dmax and L-2*ds>=F+6*ds
else:assert 0<cross<dmax and L-2*ds==F+6*ds
# Validate minimum logic independently at fixed symbolic boundary examples, no target variants.
for u,v,k in ((Q(-1),Q(0),Q(2)),(Q(20),Q(0),Q(2)),(Q(4),Q(0),Q(2))):
 d0=max(Q(0),min(k,(u-v)/8)); val=max(u-2*d0,v+6*d0)
 for z in (Q(0),k,k/2):assert val<=max(u-2*z,v+6*z)
roundedsite=Q((low*10**6/Ns).__floor__(),10**6); rounded=roundedsite*Ns
assert 0<=low-rounded<Q(Ns,10**6)
control=F+C; gain=(rounded-control)/Ns
res=dict(source=pins['source.json'],parent_source=pins['parent-source.json'],parent_total_lower=str(L),free_total_lower=str(F),free_total_upper=str(G),C=C,dmax=dmax,dstar=str(ds),raw_lower_total=str(low),convex_crosscheck_total=str(convex),lower_total=str(rounded),lower_per_site=str(roundedsite),control_total=str(control),parent_only_crude=str(C+L-2*dmax),parent_only_W_nonnegative=str(L),gain_per_site=str(gain),primary_gate='1/40',verdict='PASS' if gain>=Q(1,40) else 'NONWIN',counts=dict(plaquettes=len(plaquettes),sites=sum(sites.values()),pair_incidence=sum(edges.values()),nn=len(nn),nnn=len(nnn),local_patterns=4**4,negative_controls=3),scope='literal unshifted total-density PA256 107+107; inherited bounded rounding from plain t12, no new PSD/variation or historical sampled claim')
Path('result.json').write_text(json.dumps(res,indent=2)+'\n')
print('C',C,'dstar',float(ds),'Lext',float(rounded),'site',float(roundedsite),'gain/site',float(gain),res['verdict'])
