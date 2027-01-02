#!/usr/bin/env python3
"""Read-only Atom2 S14 A actual independent audit, no producer import."""
import pathlib,json,hashlib,math,re,csv,io,sys
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
T=pathlib.Path('/tmp');stem='Atom2-Li-Be-augccpcv5z-two-S14-contracted-fixed-upper-refinement'
S=T/(stem+'-LaneA-actual-20270102');R=T/(stem+'-LaneA-native-20270102');Z=T/(stem+'-LaneA-actual-seal-20270102');C=T/(stem+'-common-20270102')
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
def audit_row(r,e,syn):
 ex,co=source_metadata(e,syn)
 for k in ('id','index','N','Z','N_up','N_dn','basis','source_git','source_sha','section_sha'):ck(r[k]==e[k],'row source '+k)
 ck(r['factor']==1 and r['status']==('VALID-SYNTHETIC' if syn else 'VALID'),'row status')
 p=r['proof'];ck(p['method']=='normalized-pair-Gram-Wick' and p['grid_pow2']==256 and p['contracted_frame']=='literal-phi0-phi1' and p['exponents']==ex and p['coefficients']==co,'proof method/source')
 ck([p[k]for k in ('primitive_pair_count','unique_kernel_count','ordered_pair_count','ordered_quartet_count')]==[105,5565,196,38416],'proof count')
 a=list(map(F,ex));c=[list(map(F,z)) for z in co];ck(len(a)==14 and len(set(a))==14 and all(x>0 for x in a),'exponents')
 ckiv(p['pi_interval'],PI,'pi')
 # Independent unnormalized radial primitive formulas, then explicit normalization
 # (2a)^(3/4), with pi powers analytically removed.
 norm=[(V(2*x)*V(2*x).sqrt()).sqrt()for x in a]
 ps=pairs(14);ordinal={z:i for i,z in enumerate(ps)};kern=[]
 for q,((i,j),record) in enumerate(zip(ps,p['primitive_pairs'],strict=True)):
  ck(record[:2]==[i,j],'ordered primitive');A=a[i]+a[j];n=norm[i]*norm[j];den=V(A)*V(A).sqrt()
  z=[n/den,n*V(3*a[i]*a[j])/(V(A)*den),-2*e['Z']*n/(PI.sqrt()*A)]
  if i==j:z[0]=V(1);z[1]=V(F(3,2)*a[i])
  for w,v in zip(record[2:],z,strict=True):ckiv(w,v,'primitive '+str(q))
  kern.append(z)
 eri={};ks=pairs(105)
 for q,((u,v),record) in enumerate(zip(ks,p['primitive_eri'],strict=True)):
  ck(record[:2]==[u,v],'ordered raw ERI');i,j=ps[u];k,l=ps[v];A=a[i]+a[j];B=a[k]+a[l]
  z=2*norm[i]*norm[j]*norm[k]*norm[l]/(PI.sqrt()*A*B*V(A+B).sqrt())
  ckiv(record[2],z,'primitive ERI '+str(q));eri[u,v]=z
 op=pairs(2);oc={z:i for i,z in enumerate(op)}
 def key(i,j,k,l):return tuple(sorted((ordinal[tuple(sorted((i,j)))],ordinal[tuple(sorted((k,l)))])))
 weights=[[c[i][u]*c[j][v]+(c[i][v]*c[j][u]if u!=v else 0)for u,v in ps]for i,j in op]
 ck(p['contraction']['pair_weights']==[[str(v)for v in z]for z in weights],'literal exact pair weights')
 # Independently full ordered pair and quartet loops, no triangular multiplicity trick.
 ordered=list(product(range(14),repeat=2));cp=[{(u,v):V(c[i][u]*c[j][v])for u,v in ordered}for i,j in op]
 def one(q):
  return [[sumv(V(c[i][u]*c[j][v])*kern[ordinal[tuple(sorted((u,v)))]][q]for u,v in ordered)for j in range(2)]for i in range(2)]
 S0=one(0);T0=one(1);N0=one(2);H0=[[T0[i][j]+N0[i][j]for j in range(2)]for i in range(2)]
 for n,v in [('gram',S0),('kinetic',T0),('nuclear',N0),('h',H0)]:matcheck(p[n],v,n)
 obs=pairs(3);sums=[[0,0]for _ in obs];visits=0
 for u,v in ordered:
  lhs=[m[u,v]for m in cp]
  for k,l in ordered:
   rhs=[m[k,l]for m in cp];g=eri[key(u,v,k,l)]
   for n,(i,j) in enumerate(obs):
    z=lhs[i]*rhs[j]*g;sums[n][0]+=z.l;sums[n][1]+=z.h
   visits+=1
 ck(visits==38416,'full ordered quartets')
 uniq={k:V(v[0],v[1],True)for k,v in zip(obs,sums)}
 for n,(k,v) in enumerate(uniq.items()):ckiv(p['contraction']['unique_contracted_eri'][n],v,'unique contracted ERI')
 E={(i,j,k,l):uniq[tuple(sorted((oc[tuple(sorted((i,j)))],oc[tuple(sorted((k,l)))])))]for i,j,k,l in product(range(2),repeat=4)}
 for (k,v),z in zip(E.items(),p['contracted_eri'],strict=True):ck(z[:4]==list(k),'ordered16');ckiv(z[4],v,'contracted ERI')
 n=p['normalization'];det=S0[0][0]*S0[1][1]-S0[0][1]*S0[1][0];ck(det.l>0,'positive det');ckiv(n['determinant'],det,'det')
 P=[[S0[1][1]/det,-S0[0][1]/det],[-S0[1][0]/det,S0[0][0]/det]]
 matcheck(n['inverse'],P,'inverse');matcheck(n['identity'],mm(S0,P),'identity')
 U=P;B=P if e['N_dn']==2 else [[1/S0[0][0],V(0)],[V(0),V(0)]]
 for name,W,num in [('up',U,e['N_up']),('down',B,e['N_dn'])]:
  matcheck(n['D_up'if name=='up' else'D_dn'],W,name);tmp=mm(W,S0);trace=tmp[0][0]+tmp[1][1];ckiv(n[name]['trace'],trace,name+' trace');ck(trace.l<=num*Q<=trace.h,'exact spin trace')
  tmp=mm(tmp,W);rr=[[tmp[i][j]-W[i][j]for j in range(2)]for i in range(2)];matcheck(n[name]['projector_residual'],rr,name+' residual')
  ck(all(x.l<=0<=x.h for row in rr for x in row),'projector algebra')
 Ptot=[[U[i][j]+B[i][j]for j in range(2)]for i in range(2)]
 one=[[Ptot[i][j]*H0[i][j]for j in range(2)]for i in range(2)]
 direct=[];exchange=[]
 for (i,j,k,l),g in E.items():
  direct.append(Ptot[i][j]*Ptot[k][l]*g*F(1,2))
  exchange.append([-U[i][k]*U[j][l]*g*F(1,2),-B[i][k]*B[j][l]*g*F(1,2)])
 con=p['contraction'];matcheck(con['one_terms'],one,'one terms');matcheck(con['exchange_terms'],exchange,'exchange terms')
 for q,z in enumerate(direct):ckiv(con['direct_terms'][q],z,'direct term')
 v1=sumv(x for row in one for x in row);v2=sumv(direct);v3=sumv(x for row in exchange for x in row);total=v1+v2+v3
 for k,v in [('one_body',v1),('wick_direct',v2),('wick_exchange',v3),('total',total)]:ckiv(p['component_intervals'][k],v,k)
 ckiv(p['energy_interval'],total,'energy');lo,hi=map(int,p['energy_interval']);ck(F(hi-lo,D)<=F(1,10**8),'width')
 upper=F(ce(F(hi,D)*10**9),10**9);ck(F(r['upper_total'])==F(r['upper_physical'])==upper and r['negative']==(upper<0),'tick/sign')
 if syn:ck(all(r[k]is None for k in ('lower','prior_upper','gain','material')),'synthetic marker')
 else:
  ck(r['lower']==e['lower'] and r['prior_upper']==e['prior_upper'] and upper>=F(e['lower']) and F(r['gain'])==F(e['prior_upper'])-upper and r['material']==(F(r['gain'])>=F(1,2)),'lower/prior/material')
 print('ROW PASS',r['id'],'105/5565/38416 ordered',str(upper),flush=True)

def main():
 stage={p.name for p in S.iterdir()};native={p.name for p in R.iterdir()}
 ck(len(stage)==40 and len(native)==4,'actual roles')
 st=manifest(Z/'STAGE-SHA256.txt','2c6f3e7aa9e5712407c4516b98aaf4e6d1a488db71249b33fd7a9661f516defb',stage);nt=manifest(Z/'NATIVE-SHA256.txt','7f1571c0f9a360314b10822bcf9df43cab8b3d3ac342d81bc1de453058cc0780',native)
 check_files(S,st);check_files(R,nt)
 ck(st['TARGET.json']=='c8c8c930a5a3f85c3a1e57f76b9fac446a6cb4d1a76bf020a44c1bb8a2dd7d65' and nt['NATIVE.json']=='30b117c778ea761dcab5f91aabd318f588b0ed9b8d320b96393fbb34edf9dd3b','exact target/native pinned')
 common={p.name for p in C.iterdir()};m=manifest(T/'Atom2-S14-common30-manifest-2027-01-02.sha256','23a0fa322bde77ce245c5f0ad01de00cfa31a7ff92abc10113f922e430e2e111',common);ck(len(common)==30,'common roles');check_files(C,m)
 static=common|{'checker.py','SOURCE-REVIEW.md','OWNERSHIP.json'};entry=static|{'PRELOCK.sha256','AUTH.json'}
 ck(stage==entry|{'GENERIC.json','GENERIC-PILOT.json','ROW-0.json','ROW-1.json','TARGET.json'},'full roles')
 a=J(S/'AUTH.json');own=J(S/'OWNERSHIP.json');n=J(R/'NATIVE.json')
 pre=manifest(S/'PRELOCK.sha256',n['prelock_sha'],static);check_files(S,pre);ck(all(pre[k]==v for k,v in m.items()),'common closure stage')
 ck(a['status']=='AUTHORIZED-ONCE' and a['lane']=='A' and a['cpu']==2 and a['claim_commit']=='6cf928c2d0b18fee89e6fd1727229edb691be6b8' and a['claim_git']=='76ab22022d981ac218c7616a3962baf1ad3a3c93' and a['audit']=='9bf7a1e0596422095cc5e64cc8a0320064f7332a4d247ca18c7e39e1a015c517' and a['common_manifest_sha']=='23a0fa322bde77ce245c5f0ad01de00cfa31a7ff92abc10113f922e430e2e111','auth literal')
 ck(own==dict(claim_commit=a['claim_commit'],claim_git=a['claim_git'],audit=a['audit'],common_manifest_sha=a['common_manifest_sha'],lane='A',cpu=2,scope=stem,stage=S.name,source_review_sha=pre['SOURCE-REVIEW.md']),'ownership')
 ck(a['checker_sha']==pre['checker.py']=='0cb0da2dfc14a3ec07966d4093f54912f36f54df10d5ae48c10dd82eee961da1' and a['source_review_sha']==pre['SOURCE-REVIEW.md']=='3a80e127dd731d38dcd522acdd47d9b1c7998a03c44672c879935e88820c3728' and a['ownership_sha']==pre['OWNERSHIP.json'] and a['prelock_sha']==n['prelock_sha'],'source authority')
 config=T/(stem+'-LaneA-native-config.json');cfg=J(config);co=J(T/(stem+'-COMMON-CLOCK.json'))
 ck(H(config.read_bytes())==n['config_sha'] and H((T/(stem+'-COMMON-CLOCK.json')).read_bytes())==n['common_clock_sha'] and H((S/'AUTH.json').read_bytes())==n['auth_sha'],'native auth/config')
 ck(n['status']=='PASS' and n['native_exit']==0 and n['guard_stop'] is None and n['remaining_processes']==[] and n['residue_observed']==[] and n['cpu']==2 and n['prior_a_pin_sha'] is None and n['native_cpu_s']>0,'actual native terminal')
 ck(a['start_ns']==co['combined_start_ns']==1798916952342339784 and co['combined_hard_ns']==1798917552342339784 and a['hard_ns']-a['start_ns']==120*10**9 and a['hard_mono_ns']-a['start_mono_ns']==120*10**9 and co['combined_hard_mono_ns']-co['combined_start_mono_ns']==600*10**9,'original clocks')
 for t,k,l in [('epoch','start_ns','hard_ns'),('mono','start_mono_ns','hard_mono_ns')]:ck(a[k]<=n['launch_'+t+'_ns']<n['finish_'+t+'_ns']<a[l],'native chronology')
 ck(n['aggregate_hwm_bound_bytes']==n['parent_hwm_bytes']+n['wait4_hwm_bytes']<128*M and n['peak_observed_AS_bytes']<=128*M and n['peak_observed_RSS_bytes']<128*M,'native memory caps')
 for p,h in cfg['support_hashes'].items():ck(H(pathlib.Path(p).read_bytes())==h,'actual release support')
 rel=J(X/'RELEASE-A.json');ck(H((X/'RELEASE-A.json').read_bytes())==n['release_sha'] and rel['active']==pre['checker.py'],'actual release chain')
 frames=[json.loads(x)for x in (R/'monitor.jsonl').read_bytes().splitlines()]
 ck(len(frames)==n['samples']==n['limit_samples']>0,'complete native frames')
 limits=[[128*M,128*M],[120,120],[16*M,16*M],[0,0]]
 for f in frames:
  tt=f['tree'];ck(len(tt)==2 and all(x[2]>0 and x[3]>0 for x in tt) and sum(x[2]for x in tt)==f['as_bytes']<=128*M and sum(x[3]for x in tt)==f['rss_bytes']<128*M and {x[0]for x in tt}==set(map(int,f['limits_by_pid'])),'actual frame census/cap')
  ck(any(x[0]==n['pid'] and x[1]==n['direct_birth']for x in tt) and f['direct_birth']==n['direct_birth'] and f['exec_identity']==n['exec_identity'],'direct identity')
  ck(all(z=={'affinity':[2],'limits':limits}for z in f['limits_by_pid'].values()) and a['start_ns']<=f['epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=f['mono_ns']<a['hard_mono_ns'] and 0<f['owned_bytes']<14*M and 0<f['external_bytes']<14*M and (f['prospective_evidence_bytes'] is None or 0<f['prospective_evidence_bytes']<14*M),'actual native frame limits/clocks/evidence')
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
 print('PASS independent A actual stage40 native4 26 controls 220 complete monitor frames; Q',g['qualification_ns'],'actual owned',owned,'external',ext,'native',nt['NATIVE.json'],'target',st['TARGET.json'],flush=True)
if __name__=='__main__':main()
