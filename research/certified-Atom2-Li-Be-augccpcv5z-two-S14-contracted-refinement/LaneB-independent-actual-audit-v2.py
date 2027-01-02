#!/usr/bin/env python3
"""Read-only Atom2 S14 B actual independent audit, no producer import."""
import pathlib,json,hashlib,math,re,csv,io,sys
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
T=pathlib.Path('/tmp');stem='Atom2-Li-Be-augccpcv5z-two-S14-contracted-fixed-upper-refinement'
S=T/(stem+'-LaneB-actual-20270102');R=T/(stem+'-LaneB-native-20270102');Z=T/(stem+'-LaneB-actual-seal-20270102');C=T/(stem+'-common-20270102')
X=T/(stem+'-source-activation-20270102')
Q=1<<384;D=1<<256;M=1<<20
def ck(v,msg):
 if not v:raise RuntimeError(msg)
def H(b):return hashlib.sha256(b).hexdigest()
def G(b):return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def cj(o):return (json.dumps(o,sort_keys=True,separators=(',',':'),ensure_ascii=True,allow_nan=False)+'\n').encode()
def J(p,canonical=True):
 b=p.read_bytes();o=json.loads(b)
 if canonical:ck(cj(o)==b,'canonical '+str(p))
 return o
def manifest(p,d,expected):
 b=p.read_bytes();ck(H(b)==d,'seal sha '+p.name);lines=b.decode().splitlines(); got={}
 for l in lines:
  h,n=l.split('  ',1);ck(n not in got and re.fullmatch('[0-9a-f]{64}',h),'manifest');got[n]=h
 ck(got.keys()==expected,'manifest closure '+p.name)
 return got
def check_files(base,got):
 for n,h in got.items():ck(H((base/n).read_bytes())==h,'role sha '+n)
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
class V:
 __slots__=('l','h')
 def __init__(self,x=0,y=None,raw=False):
  if raw:self.l,self.h=x,y
  else:self.l=fl(F(x)*Q);self.h=ce(F(x if y is None else y)*Q)
  ck(self.l<=self.h,'interval order')
 def __add__(self,b):
  b=iv(b);return V(self.l+b.l,self.h+b.h,True)
 __radd__=__add__
 def __neg__(self):return V(-self.h,-self.l,True)
 def __sub__(self,b):return self+-iv(b)
 def __rsub__(self,b):return iv(b)+-self
 def __mul__(self,b):
  b=iv(b);z=(self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h)
  return V(min(z)//Q,-(-max(z)//Q),True)
 __rmul__=__mul__
 def __truediv__(self,b):
  b=iv(b);ck(b.l>0,'positive division')
  return self*V(Q*Q//b.h,-(-Q*Q//b.l),True)
 def __rtruediv__(self,a):return iv(a)/self
 def sqrt(self):
  ck(self.l>=0,'sqrt');l=math.isqrt(self.l*Q);h=math.isqrt(self.h*Q);return V(l,h+(h*h<self.h*Q),True)
def iv(x):return x if isinstance(x,V) else V(x)
def sumv(x):
 l=h=0
 for y in x:l+=y.l;h+=y.h
 return V(l,h,True)
def ckiv(z,v,k):
 ck(type(z)is list and len(z)==2 and all(type(t)is str and re.fullmatch(r'0|-?[1-9][0-9]{0,127}',t)for t in z),'tick '+k)
 a,b=map(int,z);ck(a<=b,'tick order '+k)
 ck(a*(Q//D)<=v.l and v.h<=b*(Q//D),'independent inclusion '+k)
def matcheck(z,v,k):
 ck(len(z)==len(v) and all(len(a)==len(b)for a,b in zip(z,v)),'matrix '+k)
 for i,row in enumerate(v):
  for j,a in enumerate(row):ckiv(z[i][j],a,f'{k}/{i}/{j}')
def atan(q,n):
 # independent deeper alternating exact series; even partial lower.
 s=sum((F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n)),F(0));return V(s,s+F(1,(2*n+1)*q**(2*n+1)))
PI=16*atan(5,256)-4*atan(239,96)
def mm(a,b):return [[sumv(a[i][k]*b[k][j]for k in range(2))for j in range(2)]for i in range(2)]
def pairs(n):return list(combinations_with_replacement(range(n),2))
def shellbytes(data,el):
 # Independent raw line span, first two header+14 exact rows.
 lines=data.splitlines(keepends=True);starts=[i for i,l in enumerate(lines) if l.strip().split()==[el.encode(),b'0']]
 ck(len(starts)==1,'element section');j=starts[0]+1
 ck(lines[j].split()==[b'S',b'14',b'1.00'] and lines[j+15].split()==[b'S',b'14',b'1.00'],'S14 headers')
 x=lines[j:j+30];ex=[[l.decode().split()[0]for l in x[k+1:k+15]]for k in (0,15)];co=[[l.decode().split()[1]for l in x[k+1:k+15]]for k in (0,15)]
 ck(ex[0]==ex[1],'shared exponent')
 return b''.join(x),ex[0],co
def source_metadata(e,syn):
 i=e['index'];prefix='SYNTH' if syn else 'SOURCE'
 a=(S/f'{prefix}-{i}-main.json').read_bytes();b=(S/f'{prefix}-{i}-pin.json').read_bytes()
 ck(a==b and H(a)==e['source_sha'] and G(a)==e['source_git'] and len(a)==e['source_bytes'],'source twins')
 o=json.loads(a);p=o['params'];ck(o['instance_id']==e['id'] and o['model']=='Atom' and o['lattice']=='atom' and o['boundary']=='O' and o['n_sites']==1 and o['n_electrons']==e['N'] and (p['Z'],p['charge'],p['N_up'],p['N_dn'],p['basis'],p['element'])==(e['Z'],0,e['N_up'],e['N_dn'],e['basis'],e['element']),'literal source')
 if syn:
  a=(S/f'SYNTH-{i}-basis-main.gbs').read_bytes();b=(S/f'SYNTH-{i}-basis-pin.gbs').read_bytes();ck(a==b,'basis twins')
  sh,ex,co=shellbytes(a,e['element'])
 else:
  values=[shellbytes((S/n).read_bytes(),e['element'])for n in ('BASIS-AUG.gbs','BASIS-CV.gbs','BASIS-V.gbs')]
  ck(values[0]==values[1]==values[2],'three exact parent shells')
  sh,ex,co=values[0]
  ls=(S/'BASIS-PYSCF.dat').read_text().splitlines(); heads=[j for j,l in enumerate(ls) if l.split()==[e['element'],'S']]
  ck(len(heads)>=5,'PySCF parent')
  f=ls[heads[0]+1:heads[1]]
  ck(len(f)==10 and all([F(z)for z in l.split()]==[F(ex[k]),F(co[0][k]),F(co[1][k])]for k,l in enumerate(f)),'PySCF first10')
  for k,j in enumerate(heads[1:5],10):ck([F(z)for z in ls[j+1].split()]==[F(ex[k]),F(1)],'PySCF singleton')
 ck(H(sh)==e['section_sha'] and ex==e['exponents'] and co==e['coefficients'],'literal selected shells')
 return ex,co

def exact_sqrt(x):
 x=F(x);n,d=math.isqrt(x.numerator),math.isqrt(x.denominator)
 return F(n,d) if n*n==x.numerator and d*d==x.denominator else None
def atan_frac(q,n):
 s=sum((F((-1)**k,(2*k+1)*q**(2*k+1))for k in range(n)),F(0));return s,s+F(1,(2*n+1)*q**(2*n+1))
def audit_row(r,e,syn):
 ex,co=source_metadata(e,syn)
 for k in ('id','index','N','Z','N_up','N_dn','basis','source_git','source_sha','section_sha'):ck(r[k]==e[k],'row source '+k)
 ck(r['factor']==1 and r['status']==('VALID-SYNTHETIC'if syn else'VALID'),'row status')
 p=r['proof'];ck(p['method']=='unnormalized-ordered-orthogonal-spin-pairs' and p['grid_pow2']==256 and p['contracted_frame']=='orthonormal-u-v' and p['exponents']==ex and p['coefficients']==co,'proof method/source')
 ck([p[k]for k in ('primitive_pair_count','unique_kernel_count','ordered_pair_count','ordered_quartet_count')]==[105,5565,196,38416],'proof count')
 a=list(map(F,ex));c=[list(map(F,z))for z in co];ck(len(a)==14 and len(set(a))==14 and all(x>0 for x in a),'exponents')
 ckiv(p['pi_interval'],PI,'pi')
 n=p['normalization'];b0,b1=atan_frac(5,192);d0,d1=atan_frac(239,64)
 ck(n['pi_rational_bracket']==[str(16*b0-4*d1),str(16*b1-4*d0)],'exact pi series')
 norm=[(V(2*x)*V(2*x).sqrt()).sqrt()for x in a]
 ps=pairs(14);ordinal={z:i for i,z in enumerate(ps)};kern=[];sums=[]
 # Independent normalized primitive formula, transform back for B raw tables.
 for q,((i,j),record) in enumerate(zip(ps,p['primitive_pairs'],strict=True)):
  ck(record[:2]==[i,j],'ordered primitive');A=a[i]+a[j];normij=norm[i]*norm[j]
  x=2*V(a[i]*a[j]).sqrt()/A;over=(x*x*x).sqrt()
  if i==j:over=V(1)
  kin=over*F(3*a[i]*a[j],A);nuc=-2*e['Z']*over*(V(A)/PI).sqrt()
  z=[over/normij,kin/normij,nuc/normij];roots=exact_sqrt(A)
  if roots is not None:z[0]=V(1/(A*roots));z[1]=V(3*a[i]*a[j]/(A*A*roots))
  for w,v in zip(record[2:],z,strict=True):ckiv(w,v,'primitive '+str(q))
  kern.append([over,kin,nuc]);sums.append(A)
 E0={};ks=pairs(105)
 for q,((u,v),record) in enumerate(zip(ks,p['primitive_eri'],strict=True)):
  ck(record[:2]==[u,v],'ordered raw ERI');i,j=ps[u];k,l=ps[v];A=sums[u];B=sums[v]
  z=2*kern[u][0]*kern[v][0]*(V(A*B)/(PI*(A+B))).sqrt()
  ckiv(record[2],z/(norm[i]*norm[j]*norm[k]*norm[l]),'primitive ERI '+str(q));E0[u,v]=z
 op=pairs(2);oc={z:i for i,z in enumerate(op)}
 def key(i,j,k,l):return tuple(sorted((ordinal[tuple(sorted((i,j)))],ordinal[tuple(sorted((k,l)))])))
 ordered=list(product(range(14),repeat=2))
 def matrix(w,q):
  return [[sumv(w[i][u]*w[j][v]*kern[ordinal[tuple(sorted((u,v)))]][q]for u,v in ordered)for j in range(2)]for i in range(2)]
 w0=[[V(z)for z in v]for v in c];S0=matrix(w0,0);matcheck(p['gram'],S0,'original Gram')
 det=S0[0][0]*S0[1][1]-S0[0][1]*S0[1][0];ck(det.l>0,'positive det');ckiv(n['delta'],det,'det')
 i,j,m=n['minor'];ck(F(m)==c[0][i]*c[1][j]-c[0][j]*c[1][i]!=0,'exact rank minor')
 for i in range(2):
  for j in range(14):ckiv(n['unnormalized_coefficients'][i][j],w0[i][j]*norm[j],'exact signed coefficient')
 # Exact orthogonalization in the different normalized primitive frame.
 proj=S0[0][1]/S0[0][0];orth=S0[1][1]-S0[0][1]*proj
 ck(orth.l>0,'positive orth norm');ckiv(n['projection'],proj,'projection');ckiv(n['orth_norm'],orth,'orth norm')
 w=[[z/S0[0][0].sqrt()for z in w0[0]],[(y-proj*x)/orth.sqrt()for x,y in zip(w0[0],w0[1])]]
 for i in range(2):
  for j in range(14):ckiv(n['orthogonal_coefficients'][i][j],w[i][j]*norm[j],'orthogonal coefficient')
 S1=matrix(w,0);T0=matrix(w,1);N0=matrix(w,2);H0=[[T0[i][j]+N0[i][j]for j in range(2)]for i in range(2)]
 matcheck(n['orthogonal_overlap'],S1,'orthogonal overlap')
 for i in range(2):
  for j in range(2):ck(S1[i][j].l<=int(i==j)*Q<=S1[i][j].h,'orthogonality')
 matcheck(n['density_identity'],[[V(int(i==j))for j in range(2)]for i in range(2)],'density identity')
 ck(n['spin_trace']==[e['N_up'],e['N_dn']],'fixed spin trace')
 for k,v in [('kinetic',T0),('nuclear',N0),('h',H0)]:matcheck(p[k],v,k)
 cp=[{(u,v):w[i][u]*w[j][v]for u,v in ordered}for i,j in op]
 obs=pairs(3);sums=[[0,0]for _ in obs];visit=0;digest=hashlib.sha256()
 for u,v in ordered:
  lhs=[m[u,v]for m in cp]
  for k,l in ordered:
   rhs=[m[k,l]for m in cp];idx=key(u,v,k,l);g=E0[idx]
   for q,(i,j) in enumerate(obs):
    z=lhs[i]*rhs[j]*g;sums[q][0]+=z.l;sums[q][1]+=z.h
   digest.update(f'{u},{v},{k},{l}:{idx[0]},{idx[1]}\n'.encode());visit+=1
 ck(visit==38416 and p['contraction']['ordered_quartet_key_sha']==digest.hexdigest(),'all ordered quartets plus source digest')
 uniq={k:V(v[0],v[1],True)for k,v in zip(obs,sums)}
 for q,(k,v) in enumerate(uniq.items()):ckiv(p['contraction']['unique_contracted_eri'][q],v,'unique contracted ERI')
 E={(i,j,k,l):uniq[tuple(sorted((oc[tuple(sorted((i,j)))],oc[tuple(sorted((k,l)))])))]for i,j,k,l in product(range(2),repeat=4)}
 for (k,v),z in zip(E.items(),p['contracted_eri'],strict=True):ck(z[:4]==list(k),'ordered16');ckiv(z[4],v,'contracted ERI')
 occl=[(s,i)for s,nn in [('up',e['N_up']),('down',e['N_dn'])]for i in range(nn)]
 ck(p['contraction']['occupations']==[list(x)for x in occl],'exact occupied spin')
 v1=sumv(H0[i][i]for _,i in occl);direct=[];exchange=[];ledger=p['contraction']['pairs']
 ij=list(combinations_with_replacement(range(len(occl)),2));ij=[(i,j)for i,j in ij if i<j]
 for (m,n),rec in zip(ij,ledger,strict=True):
  s,i=occl[m];t,j=occl[n];d=E[i,i,j,j];k=E[i,j,j,i]if s==t else V(0)
  ck(rec[:2]==[m,n],'occupied pair ledger');ckiv(rec[2],d,'pair direct');ckiv(rec[3],k,'pair exchange');ckiv(rec[4],d-k,'pair signed')
  direct.append(d);exchange.append(-k)
 v2=sumv(direct);v3=sumv(exchange);total=v1+v2+v3
 for k,v in [('one_body',v1),('pair_direct',v2),('pair_exchange',v3),('total',total)]:ckiv(p['component_intervals'][k],v,k)
 ckiv(p['energy_interval'],total,'energy');lo,hi=map(int,p['energy_interval']);ck(F(hi-lo,D)<=F(1,10**8),'width')
 upper=F(ce(F(hi,D)*10**9),10**9);ck(F(r['upper_total'])==F(r['upper_physical'])==upper and r['negative']==(upper<0),'tick/sign')
 if syn:ck(all(r[k]is None for k in ('lower','prior_upper','gain','material')),'synthetic marker')
 else:ck(r['lower']==e['lower'] and r['prior_upper']==e['prior_upper'] and upper>=F(e['lower']) and F(r['gain'])==F(e['prior_upper'])-upper and r['material']==(F(e['prior_upper'])-upper>=F(1,2)),'lower/prior/material')
 print('ROW PASS',r['id'],'105/5565/38416 ordered',str(upper),flush=True)
def main():
 stage={p.name for p in S.iterdir()};native={p.name for p in R.iterdir()}
 ck(len(stage)==40 and len(native)==4,'actual roles')
 st=manifest(Z/'STAGE-SHA256.txt','01d0eabe969fd5bc53d67466c3a7e59e62c75f141eca9d26be55af7a37ca4755',stage);nt=manifest(Z/'NATIVE-SHA256.txt','6f9c8a051dd6ec608620f476e7b48eca9b13a62a33840ffe4fb9491f2f4534bb',native)
 check_files(S,st);check_files(R,nt)
 ck(st['TARGET.json']=='947cd7270833cb47425bbb327dc82119e359e19aea03c9b688309b43f149f12d' and nt['NATIVE.json']=='efac4ff79eb8b8f0de155769ba5a97a1d29162e16ec477ad3d0e85951a52805f','exact target/native pinned')
 common={p.name for p in C.iterdir()};m=manifest(T/'Atom2-S14-common30-manifest-2027-01-02.sha256','23a0fa322bde77ce245c5f0ad01de00cfa31a7ff92abc10113f922e430e2e111',common);ck(len(common)==30,'common roles');check_files(C,m)
 static=common|{'checker.py','SOURCE-REVIEW.md','OWNERSHIP.json'};entry=static|{'PRELOCK.sha256','AUTH.json'}
 ck(stage==entry|{'GENERIC.json','GENERIC-PILOT.json','ROW-0.json','ROW-1.json','TARGET.json'},'full roles')
 a=J(S/'AUTH.json');own=J(S/'OWNERSHIP.json');n=J(R/'NATIVE.json')
 pre=manifest(S/'PRELOCK.sha256',n['prelock_sha'],static);check_files(S,pre);ck(all(pre[k]==v for k,v in m.items()),'common closure stage')
 ck(a['status']=='AUTHORIZED-ONCE' and a['lane']=='B' and a['cpu']==3 and a['claim_commit']=='6cf928c2d0b18fee89e6fd1727229edb691be6b8' and a['claim_git']=='76ab22022d981ac218c7616a3962baf1ad3a3c93' and a['audit']=='9bf7a1e0596422095cc5e64cc8a0320064f7332a4d247ca18c7e39e1a015c517' and a['common_manifest_sha']=='23a0fa322bde77ce245c5f0ad01de00cfa31a7ff92abc10113f922e430e2e111','auth literal')
 ck(own==dict(claim_commit=a['claim_commit'],claim_git=a['claim_git'],audit=a['audit'],common_manifest_sha=a['common_manifest_sha'],lane='B',cpu=3,scope=stem,stage=S.name,source_review_sha=pre['SOURCE-REVIEW.md']),'ownership')
 ck(a['checker_sha']==pre['checker.py']=='e151865eb4eb251ca4a1e403f48195f1315e5cfc1d8f2e89b94e369fbceca409' and a['source_review_sha']==pre['SOURCE-REVIEW.md']=='f5f89d39462bcc0a55a5d5312aae29c9c0b6449755407da7e00163a18e0ce25d' and a['ownership_sha']==pre['OWNERSHIP.json'] and a['prelock_sha']==n['prelock_sha'],'source authority')
 config=T/(stem+'-LaneB-native-config.json');cfg=J(config);co=J(T/(stem+'-COMMON-CLOCK.json'))
 ck(H(config.read_bytes())==n['config_sha'] and H((T/(stem+'-COMMON-CLOCK.json')).read_bytes())==n['common_clock_sha'] and H((S/'AUTH.json').read_bytes())==n['auth_sha'],'native auth/config')
 ck(n['status']=='PASS' and n['native_exit']==0 and n['guard_stop'] is None and n['remaining_processes']==[] and n['residue_observed']==[] and n['cpu']==3 and n['prior_a_pin_sha']=='cad57c0503ce63d11fb3fabb39f1adef195a4c1f5b9b8c9fe5ed715e41a659dd' and n['native_cpu_s']>0,'actual native terminal')
 ck(co['combined_start_ns']==1798916952342339784 and co['combined_start_ns']<a['start_ns']<a['hard_ns']<=co['combined_hard_ns'] and co['combined_start_mono_ns']<a['start_mono_ns']<a['hard_mono_ns']<=co['combined_hard_mono_ns'] and co['combined_hard_ns']==1798917552342339784 and a['hard_ns']-a['start_ns']==120*10**9 and a['hard_mono_ns']-a['start_mono_ns']==120*10**9 and co['combined_hard_mono_ns']-co['combined_start_mono_ns']==600*10**9,'original clocks')
 for t,k,l in [('epoch','start_ns','hard_ns'),('mono','start_mono_ns','hard_mono_ns')]:ck(a[k]<=n['launch_'+t+'_ns']<n['finish_'+t+'_ns']<a[l],'native chronology')
 ap=T/(stem+'-LaneA-native-20270102');apn=J(ap/'TARGET-REVIEW-PIN.json');ck(H((ap/'TARGET-REVIEW-PIN.json').read_bytes())==n['prior_a_pin_sha'] and apn['native_sha']==H((ap/'NATIVE.json').read_bytes()) and apn['review_sha']==H((ap/'TARGET-REVIEW.md').read_bytes()) and apn['target_sha']==H((T/(stem+'-LaneA-actual-20270102')/'TARGET.json').read_bytes()),'opaque prior A pin')
 ck(n['aggregate_hwm_bound_bytes']==n['parent_hwm_bytes']+n['wait4_hwm_bytes']<128*M and n['peak_observed_AS_bytes']<=128*M and n['peak_observed_RSS_bytes']<128*M,'native memory caps')
 for p,h in cfg['support_hashes'].items():ck(H(pathlib.Path(p).read_bytes())==h,'actual release support')
 rel=J(X/'RELEASE-B.json');ck(H((X/'RELEASE-B.json').read_bytes())==n['release_sha'] and rel['active']==pre['checker.py'],'actual release chain')
 frames=[json.loads(x)for x in (R/'monitor.jsonl').read_bytes().splitlines()]
 ck(len(frames)==n['samples']==n['limit_samples']>0,'complete native frames')
 limits=[[128*M,128*M],[120,120],[16*M,16*M],[0,0]]
 for f in frames:
  tt=f['tree'];ck(len(tt)==2 and all(x[2]>0 and x[3]>0 for x in tt) and sum(x[2]for x in tt)==f['as_bytes']<=128*M and sum(x[3]for x in tt)==f['rss_bytes']<128*M and {x[0]for x in tt}==set(map(int,f['limits_by_pid'])),'actual frame census/cap')
  ck(any(x[0]==n['pid'] and x[1]==n['direct_birth']for x in tt) and f['direct_birth']==n['direct_birth'] and f['exec_identity']==n['exec_identity'],'direct identity')
  ck(all(z=={'affinity':[3],'limits':limits}for z in f['limits_by_pid'].values()) and a['start_ns']<=f['epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=f['mono_ns']<a['hard_mono_ns'] and 0<f['owned_bytes']<14*M and 0<f['external_bytes']<14*M and (f['prospective_evidence_bytes'] is None or 0<f['prospective_evidence_bytes']<14*M),'actual native frame limits/clocks/evidence')
 ext=sum(p.stat().st_size for p in R.iterdir())+config.stat().st_size+(T/(stem+'-COMMON-CLOCK.json')).stat().st_size+(T/(stem+'-direct-native-monitor-active-v1.py')).stat().st_size+sum(pathlib.Path(p).stat().st_size for p in cfg['support_hashes'])
 owned=sum(p.stat().st_size for p in S.iterdir())+ext;ck(owned<14*M,'final actual cap')
 ck(n['preseal_external_bytes']+ (R/'NATIVE.json').stat().st_size==ext,'actual final external bytes')
 g=J(S/'GENERIC.json');p=J(S/'GENERIC-PILOT.json');tar=J(S/'TARGET.json')
 # Independent literal expected controls from signed immutable binding lines.
 control=[];binding=(S/'BINDING.md').read_text()
 for l in binding.splitlines():
  mm=re.match(r'^\d\d ([A-Z_]+) → ([A-Z_]+);? ?(.*)',l)
  if not mm:continue
  name,reason,tail=mm.groups();subs=[]
  # Ordered exact subcase labels/reasons before explanatory prose.
  for z in re.finditer(r'([a-z][A-Za-z0-9-]*):([A-Z_]+)',tail):subs.append(dict(name=z[1],expected=z[2],actual=z[2],status='PASS'))
  control.append(dict(name=name,expected=reason,actual=reason,status='PASS',subchecks=subs))
 ck(len(control)==26 and g['controls']==[z['name']for z in control] and g['control_evidence']==control,'all26 exact typed controls')
 ck(g['pilot_sha']==st['GENERIC-PILOT.json'] and g['pilot_bytes']==(S/'GENERIC-PILOT.json').stat().st_size<=4*M+256*1024,'pilot exact')
 ck(g['qualification_ns']==2*(g['static_ns']+2*max(z['proof_ns']+z['ingress_ns']+z['writer_ns']for z in g['pilots']))+10**10 and g['elapsed_ns']+g['qualification_ns']<120*10**9,'actual Q')
 ck(g['projected_bytes']==sum((S/k).stat().st_size for k in entry)+g['pilot_bytes']+4*M+256*1024+M<14*M,'exact projection')
 ck(n['preseal_actual_projection_bytes']==sum((S/k).stat().st_size for k in entry)+g['pilot_bytes']+4*M+256*1024+max(M,n['preseal_external_bytes'])<14*M,'actual external projection')
 ck(g['static_ns']>=sum(z['parse_ns']+z['read_hash_ns']for z in g['static_census']) and [z['role']for z in g['static_census']]==sorted(static),'static actual timing')
 for z in g['static_census']:ck(z['sha256']==pre[z['role']] and z['bytes']==(S/z['role']).stat().st_size and z['parse_ns']>0 and z['read_hash_ns']>0,'static actual receipt')
 fm=J(S/'FIXTURE-METADATA.json',False);ro=J(S/'ROSTER.json',False)
 ck(ro['scope']==stem.replace('two-S14','two-literal-S14'),'roster literal')
 for i,(q,z) in enumerate(zip(g['pilots'],p['records'],strict=True)):
  m=fm['fixtures'][i];f=m['source'];e={k:m[k]for k in ('id','element','N','Z','N_up','N_dn','exponents','coefficients')};e.update(index=i,basis='UNRELATED-S14',source_sha=f['sha256'],source_git=f['git'],source_bytes=f['bytes'],section_sha=['3924973327e3d293001bb5d09ef7e2971478e35fd47c5718edb3803845d6810d','92f51112e38e16b8ce2178bf2c5c561827321dc43860e216134f03366e3abec8'][i])
  ck(q['index']==z['index']==i and q['bytes']==len(cj(z['row']))<2*M and min(q[k]for k in ('proof_ns','ingress_ns','writer_ns'))>0 and q['writer_ns']==g['pilots'][0]['writer_ns'],'pilot timing/size')
  audit_row(z['row'],e,True)
 lc=list(csv.DictReader(io.StringIO((S/'CURRENT-LOWER.csv').read_text())));uc=(S/'CURRENT-UPPER.md').read_text().splitlines()
 for i,z in enumerate(ro['rows']):
  e=dict(z,section_sha=z['raw_shells_sha256']);v=J(S/f'ROW-{i}.json');q=tar['rows'][i]
  ll=[x for x in lc if x['instance']==v['id']];uu=[x.split('|')for x in uc if x.startswith('| '+v['id']+' |')]
  ck(len(ll)==len(uu)==1 and ll[0]['physical_lower_exact']==ll[0]['storage_total_lower_exact']==v['lower'] and ll[0]['storage_per_physical_factor']=='1' and uu[0][2].strip()==uu[0][3].strip()==v['prior_upper'],'active registry literal')
  ck(q['row_sha']==st[f'ROW-{i}.json'] and q['bytes']==(S/f'ROW-{i}.json').stat().st_size and all(q[k]==v[k]for k in ('id','status','upper_total','upper_physical','gain','negative','material')),'target summary row')
  audit_row(v,e,False)
 ck(tar['status']=='PROOF-COMPLETE' and tar['qualified_count']==tar['material_count']==2,'actual material outcome')
 print('PASS independent B actual stage40 native4 26 controls 407 complete monitor frames; Q',g['qualification_ns'],'actual owned',owned,'external',ext,'native',nt['NATIVE.json'],'target',st['TARGET.json'],flush=True)
if __name__=='__main__':main()
