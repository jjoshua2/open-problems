import json, hashlib, math, itertools, pathlib, functools,csv
from fractions import Fraction as F
from decimal import Decimal
P=pathlib.Path('/tmp/HEG3D-four-production-recovery-LaneA-actual-20270102'); R=pathlib.Path('/tmp/HEG3D-four-production-recovery-root-native-20270102/A'); X=pathlib.Path('/tmp/HEG3D-four-production-recovery-parent-direct-20270102')
def sha(b):return hashlib.sha256(b).hexdigest()
def H(p):return sha(p.read_bytes())
def J(p):return json.loads(p.read_bytes())
def C(v):return (json.dumps(v,sort_keys=True,separators=(',',':'))+'\n').encode()
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def manifest(p,count):
 d={n:h for h,n in (x.split('  ') for x in p.read_text().splitlines())};assert len(d)==count and all(H(P/n)==h for n,h in d.items());return d
def overlap(x,y):
 assert x[0]<=x[1] and y[0]<=y[1] and max(x[0],y[0])<=min(x[1],y[1]),(x,y)
def contains(x,y): assert x[0]<=y[0]<=y[1]<=x[1],(x,y)
def V(v):return tuple(map(F,v))
D=2**384
def iv(lo,hi=None):
 lo=F(lo);hi=lo if hi is None else F(hi)
 return F(lo.numerator*D//lo.denominator,D),F(-(-hi.numerator*D//hi.denominator),D)
def add(x,y):return iv(x[0]+y[0],x[1]+y[1])
def neg(x):return -x[1],-x[0]
def sub(x,y):return add(x,neg(y))
def mul(x,y):
 a=[u*v for u in x for v in y];return iv(min(a),max(a))
def div(x,y):
 assert y[0]>0;return mul(x,iv(1/y[1],1/y[0]))
def sq(x):return iv(0 if x[0]<=0<=x[1] else min(a*a for a in x),max(a*a for a in x))
def sqrt(x):
 assert x[0]>=0
 a,b=[math.isqrt(t.numerator*D*D//t.denominator) for t in x];return F(a,D), F(b+(F(b*b,D*D)<x[1]),D)
def summ(x):
 a=iv(0)
 for b in x:a=add(a,b)
 return a
def atan(n):
 q=sum((F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(150)),F(0))
 return iv(q,q+F(1,301*n**301))
pi=sub(mul(iv(16),atan(5)),mul(iv(4),atan(239)));a=F(1,16);gam=2*a

from collections import Counter
from functools import lru_cache
def muls(x,f):return mul(x,iv(f))
def cub(x):
 out=[]
 for q in x:
  n=q.numerator*D**3//q.denominator;lo=0;hi=1<<((n.bit_length()+2)//3)
  while hi-lo>1:
   m=(hi+lo)//2
   if m**3<=n:lo=m
   else:hi=m
  out.append(lo)
 return iv(F(out[0],D),F(out[1]+1,D))
@lru_cache(None)
def scalar(t,kind):
 if t>=40:return iv(0,F(1,2**57))
 # e^t and F0 via positive beta moments; bound both remainders independently.
 e=iv(1);term=iv(1);f=iv(1);beta=F(1)
 for j in range(1,256):
  term=muls(term,t/j);e=add(e,term);beta*=F(2*j,2*j+1);f=add(f,muls(term,beta))
 tail=muls(term,t/256*F(257,217))
 E=(e[0],add(e,tail)[1]);G=(f[0],add(f,tail)[1])
 if kind=='reciprocal':return div(iv(1),E)
 a=sub(iv(1),muls(mul(sqrt(div(iv(t),pi)),div(G,E)),2));return max(0,a[0]),min(F(1),a[1])
def norm(x):return sum(v*v for v in x)
def hist(c):return [[k,v]for k,v in sorted(c.items())]
def grid(lat,kind,c):
 if lat=='sc':return set(v for v in (tuple(2*x for x in m)if kind=='real'else m for m in itertools.product(range(-c,c+1),repeat=3))if max(map(abs,v))<=c)
 # Enumerate primitive coefficients, then filter Cartesian cube; inverse half sums bound the whole cube.
 lim=3*c//2 if kind=='real'else c
 vs=[]
 for x,y,z in itertools.product(range(-lim,lim+1),repeat=3):
  v=(y+z,x+z,x+y) if kind=='real'else(-x+y+z,x-y+z,x+y-z)
  if max(map(abs,v))<=c:vs.append(v)
 assert len(vs)==len(set(vs));return set(vs)
def occupations(lat,Nup,Ndn):
 vv=sorted(grid(lat,'reciprocal',8),key=lambda v:(norm(v),v))
 assert norm(vv[max(Nup,Ndn)-1])<81
 oo=[vv[:Nup],vv[:Ndn]];cs=[]
 for os in oo:
  # Independent ordered autocorrelation and exact divide-by-two.
  c=Counter(norm(tuple(a-b for a,b in zip(x,y)))for x in os for y in os if x!=y)
  assert all(v%2==0 for v in c.values());cs.append(Counter({k:v//2 for k,v in c.items()}))
 h=cs[0]+cs[1];return oo,sum(norm(x)for os in oo for x in os),cs,h,sum((F(v,k)for k,v in h.items()),F(0))
TAIL=F(108,2**169)/(1-F(1,2**27));LARGE=F(1,2**57)
assert pi[0]>3 and F(3,4)>F(7,10) and sum(F(7,10)**k/math.factorial(k)for k in range(5))>2
def ewald(lat,p):
 v0=1 if lat=='sc'else F(1,4);A=[[1,0,0],[0,1,0],[0,0,1]] if lat=='sc'else [[0,F(1,2),F(1,2)],[F(1,2),0,F(1,2)],[F(1,2),F(1,2),0]]
 B=[[1,0,0],[0,1,0],[0,0,1]] if lat=='sc'else [[-1,1,1],[1,-1,1],[1,1,-1]]
 assert [[list(map(F,r))for r in p[k]]for k in ('primitive','reciprocal')]==[A,B] and F(p['volume0'])==v0 and all(sum(A[i][q]*B[j][q]for q in range(3))==(i==j)for i in range(3)for j in range(3))
 assert p['ewald_components']==dict(point='-2',background=str(-1/F(v0)),alpha='sqrt(pi)',volume0=str(v0)) and F(p['tail'])==TAIL and V(p['large_scalar_interval'])==(0,LARGE) and p['precision_bits']==320
 pp=V(p['pi_interval']);contains(pp,pi);parts=[]
 for kind in ('real','reciprocal'):
  v=grid(lat,kind,12);v.remove((0,0,0));c=Counter(map(norm,v));assert hist(c)==p[kind+'_histogram']
  assert [(z,n)for z,n,br,x in p[kind+'_shells']]==sorted(c.items());terms=[]
  for z,n,br,w in p[kind+'_shells']:
   f=F(z,4) if kind=='real'else z;t=muls(pi,f);assert t[0]>=0
   den=sqrt(iv(f)) if kind=='real'else muls(pi,v0*z)
   expected='LARGE' if t[0]>=40 else 'SMALL' if t[1]<=40 else 'CROSSOVER';assert br==expected
   if br=='LARGE':
    assert w is None;s=iv(0,LARGE)
   else:
    s=(scalar(t[1],kind)[0],scalar(t[0],kind)[1]);overlap(V(w),s)
   terms.append(muls(div(s,den),n))
  total=add(summ(terms),iv(0,TAIL));overlap(V(p[kind+'_sum_interval']),total);parts.append(total)
 xi=add(summ(parts),iv(-2-1/F(v0)));overlap(V(p['xi_interval']),xi)
 return xi,F(v0)
def formula(N,v0,r,M,H,xi):
 l=cub(muls(pi,F(4*N,3)*r**3/v0));K=div(muls(mul(pi,pi),2*M),sq(l));X=neg(div(iv(H),muls(mul(pi,l),v0)));S=div(muls(xi,F(N,2)),l);return l,K,X,S,summ([K,X,S])
def row(v):
 p=v['proof'];N=v['N'];lat=v['lattice'];r=F(v['rs']);oo,M,cs,h,H=occupations(lat,v['N_up'],v['N_dn']);assert [list(map(list,w))for w in oo]==[p['occupations']['up'],p['occupations']['dn']] and p['M']==M and F(p['H'])==H and p['pair_histogram']==hist(h) and p['spin_pair_histograms']==[hist(c)for c in cs] and sum(h.values())==p['pair_count']==sum(len(w)*(len(w)-1)//2 for w in oo)
 xi,v0=ewald(lat,p);l,K,X,S,U=formula(N,v0,r,M,H,xi)
 for k,a0 in zip(('side_interval','kinetic_interval','exchange_interval','self_interval','U_total_interval'),(l,K,X,S,U)):overlap(V(p[k]),a0)
 assert p['hartree_interval']==['0','0'] and V(p['U_total_interval'])==V(p['direct_interval'])==tuple(sum(F(p[w][k])for w in ('kinetic_interval','exchange_interval','self_interval'))for k in range(2))
 assert V(p['xi_interval'])[0]<=V(p['xi_interval'])[1] and V(p['xi_interval'])==tuple(sum(F(p[w][k])for w in ('real_sum_interval','reciprocal_sum_interval'))-2-1/v0 for k in range(2))
 l1,k1,x1,s1,u1=formula(N,v0,F(1),M,H,xi);scale=add(muls(k1,1/r**2),muls(add(x1,s1),1/r));overlap(V(p['dilation_interval']),scale);overlap(V(p['direct_interval']),V(p['dilation_interval']))
 st=V(p['U_total_interval']);assert st[1]-st[0]<=F(1,10**8) and V(p['U_physical_interval'])==tuple(x/N for x in st)
 tick=F(-(-st[1].numerator*10**10//st[1].denominator),10**10);assert F(v['upper_total'])==tick and F(v['upper_physical'])==tick/N and tick>=F(v['raw_lower']) and F(v['raw_lower'])==N*F(v['active_lower']) and v['factor']==N and v['negative']==(tick<0) and v['lower_sanity'] and v['status']=='PASS'
 print(lat,N,'full modes',p['pair_count'],'pairs',len(p['real_shells']),len(p['reciprocal_shells']),'shells, direct/dilation exact audit',flush=True)
 return xi,v0
def contract(lines):
 n,z,t=map(int,lines[0].split());c={}
 for x in lines[1:]:
  k,w=map(int,x.split());assert k>0 and k not in c;c[k]=w
 return n,z,t,c
def calibrate(cal,xis):
 pins=J(P/'CALIBRATION-PINS.json')
 for k,v in pins['roles'].items():
  b=(P/k).read_bytes();assert len(b)==v['bytes'] and sha(b)==v['sha256'] and git(b)==v['git']
 assert H(P/'SC54-HF-ARCHIVE-MANIFEST.sha256')==pins['SC54_archive']['manifest_sha256']
 a,b=cal;raw=(P/'SC54-HF-CONTRACT.txt').read_text().splitlines();n,z,t,c=contract(raw);oo,M,cs,h,H0=occupations('sc',27,27);assert (n,z,t)==(1,1,108) and c=={k:-v for k,v in h.items()}
 assert a['raw_contract_sha']==H(P/'SC54-HF-CONTRACT.txt') and a['source_sha']==H(P/'SC54-HF-OFFICIAL.json') and a['kinetic']==t and a['norm']==z and a['signed_shells']==hist(c) and a['overlap']
 s=J(P/'SC54-HF-OFFICIAL.json');assert s['instance_id']==a['id'] and s['params']==dict(N_up=27,N_dn=27,rs=1,twist='Gamma') and s['lattice']=='sc' and s['boundary']=='P'
 U=formula(54,F(1),F(1),M,H0,xis[0])[4];overlap(V(a['interval']),muls(U,F(1,54)));ref=V(a['reference']);assert ref==(F('.5692447294'),F('.5692447295'));overlap(ref,muls(U,F(1,54)))
 assert (P/'SC54-HF-EXACT.log').read_text().splitlines()[-1].split()[4:6]==list(map(str,ref))
 raw=(P/'FCC54-old.log').read_text().splitlines();assert raw[-1].startswith('checked ');n,z,t,c=contract(raw[:-1]);peer=(P/'FCC54-independent_full.log').read_text().splitlines();k=peer.index(raw[0]);assert peer[k:k+len(raw)-1]==raw[:-1] and n==8001 and len(c)==28
 assert b['raw_contract_sha']==H(P/'FCC54-old.log') and b['peer_sha']==H(P/'FCC54-independent_full.log') and b['source_sha']==H(P/'FCC54-official.json') and int(b['norm'])==z and int(b['kinetic'])==t and {k:int(v)for k,v in b['signed_shells']}==c and b['overlap']
 s=J(P/'FCC54-official.json');assert s['instance_id']==b['id'] and s['params']==dict(N_up=27,N_dn=27,rs=2,twist='Gamma') and s['lattice']=='fcc' and s['boundary']=='P'
 U=formula(54,F(1,4),F(2),F(t,z),-sum((F(w,z*m)for m,w in c.items()),F(0)),xis[1])[4];overlap(V(b['interval']),muls(U,F(1,54)));ref=V(b['reference']);assert ref==(F('.0265572579'),F('.0265572580'));overlap(ref,muls(U,F(1,54)))
 assert next(x for x in (P/'FCC54-independent_intervals.log').read_text().splitlines()if x.startswith('old ')).endswith('round 1e-10 265572579 265572580')
 print('SC signed9 and FCC signed28 exact historical streams and recomputed calibrated scalar overlap PASS',flush=True)
g=J(P/'GENERIC.json');raw=J(P/'GENERIC-PILOT.json');spec=J(P/'CONTROLS.json')['controls'];assert len(spec)==62 and g['controls']==[x['name']for x in spec] and raw['status']==g['status']=='PASS'
details=raw['records'][0]['row']['proof']['generic_control_records'];assert len(details)==62
for x,y in zip(spec,details):
 assert x['name']==y['name'] and y['status']=='PASS' and y['subchecks'] and all(z['status']==('ACCEPT' if z['reason']=='ACCEPT' else 'REJECT')for z in y['subchecks'])
 assert set(x['expected'].split('/'))<=set(z['reason']for z in y['subchecks']),(x,y)
xis=[]
for i,v in enumerate(raw['records']):
 z=v['row'];lat=('sc','fcc')[i];b=v['main'].encode();rr=v['roster'];a0=json.loads(b)
 assert v['index']==i and b==v['pin'].encode()==(P/f'GAMMA-SYNTH-{lat.upper()}-main.json').read_bytes()==(P/f'GAMMA-SYNTH-{lat.upper()}-pin.json').read_bytes() and len(b)==v['source_bytes']==rr['source_bytes'] and sha(b)==rr['source_sha']==z['source_sha'] and git(b)==rr['source_git']==z['source_git']
 assert z['id']==rr['id']==a0['instance_id'] and z['N']==rr['N']==a0['n_sites']==240 and z['N_dn']==z['N_up']==120 and a0['params']==dict(N_up=120,N_dn=120,rs=('13/7','17/5')[i],twist='Gamma') and z['rs']==a0['params']['rs'] and a0['model']=='HEG3D' and z['lattice']==lat==a0['lattice'] and z['boundary']=='P'==a0['boundary']
 assert len(C(z))==g['pilots'][i]['bytes']
 xis.append(row(z)[0])
calibrate(raw['records'][0]['row']['proof']['calibrations'],xis)
m=manifest(P/'GENERIC-FINAL.sha256',60);pre=manifest(P/'PRELOCK-GENERIC.sha256',51);assert set(pre)<=set(m) and all(m[k]==v for k,v in pre.items())
n=J(R/'GENERIC-NATIVE.json');x=J(X/'A-GENERIC-DIRECT-NATIVE.json');a=J(P/'AUTH-GENERIC.json');r=J(P/'GENERIC-root-receipt.json');d=J(R/'GENERIC-DISPOSITION.json')
assert H(X/'A-GENERIC-DIRECT-NATIVE.json')=='11451781182f98d6d16c8bd141440690f7fcd8e115d965191ee1b41685a9423e' and n['native_exit']==x['exit_code']==0 and n['guard_stop']==x['guard_stop']==None and n['remaining_processes']==x['remaining_processes']==[]
assert d['final_sha']==H(P/'GENERIC-FINAL.sha256') and d['native_sha']==r['native_sha']==H(R/'GENERIC-NATIVE.json')
assert n['auth_sha']==H(P/'AUTH-GENERIC.json') and n['prelock_sha']==H(P/'PRELOCK-GENERIC.sha256') and r['result_sha']==H(P/'GENERIC.json')
for f in (P/'GENERIC-monitor.json',R/'GENERIC-MONITOR.jsonl'):assert H(f)==n['monitor_sha']
assert H(X/'A-GENERIC-MONITOR.jsonl')==x['monitor_sha'] and H(X/'A-GENERIC.stdout')==x['stdout_sha'] and H(X/'A-GENERIC.stderr')==x['stderr_sha']
for k in ('start_ns','hard_ns','start_mono_ns','hard_mono_ns','combined_start_ns','combined_hard_ns','combined_start_mono_ns','combined_hard_mono_ns'):assert a[k]==n[k]==r[k]==x['clock'][k]
assert n['hard_ns']-n['start_ns']==90*10**9 and n['combined_hard_ns']-n['combined_start_ns']==900*10**9 and n['start_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<=x['observed_exit_epoch_ns']<n['hard_ns']
assert n['start_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_monotonic_ns']<=x['observed_exit_monotonic_ns']<n['hard_mono_ns']
assert 0<n['native_cpu_s']<90 and 0<x['native_cpu_s']<90 and n['samples']==n['proc_samples']>0 and x['samples']>0 and max(n['peak_AS'],n['peak_RSS'],n['aggregate_HWM'],x['peak_AS_bytes'],x['peak_RSS_bytes'],x['wait4_HWM_bytes']+x['root_parent_HWM_bytes'])<256*2**20 and max(n['peak_scratch'],x['peak_owned_bytes'])<28*2**20
q=2*(4*max(v['proof_ns'] for v in g['pilots'])+8*max(v['ingress_ns'] for v in g['pilots'])+4*max([v['writer_ns'] for v in g['pilots']]+[g['writer_proxy']['writer_ns']]))+15*10**9
assert q==g['qualification_ns']==r['qualification_ns']<180*10**9 and 0<g['elapsed_ns']<=r['elapsed_ns']<90*10**9
b=(P/'GENERIC-WRITER-PROXY.bin').read_bytes();assert len(b)==131072 and sha(b)==g['writer_proxy']['sha']=='5b8c24b5580d0ce6bcf2fd46fd3b286972e78b60bba59266e3e6e7c942519cfd'
existing=sum((P/k).stat().st_size for k in set(pre)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr','GENERIC-PILOT.json','GENERIC-WRITER-PROXY.bin'})
assert g['projected_bytes']==existing+4*131072+262144<28*2**20
print('62 controls exact roster actual native0, all roles/native/outer clocks/caps, Q',q,'projection',g['projected_bytes'],'GFINAL',d['final_sha'],'PASS',flush=True)

common={k:v for k,v in pre.items()if k not in ('checker.py','SOURCE-REVIEW.md','OWNERSHIP.json')};assert len(common)==48 and sha(''.join(common[k]+'  '+k+'\n'for k in sorted(common)).encode())=='212391e0d0e1c4e9b05bfbcb067fb418d5c93f497800f09d49bdf89a7c5a792e'
tm=manifest(P/'TARGET-FINAL.sha256',72);tp=manifest(P/'PRELOCK-TARGET.sha256',63)
assert len(manifest(P/'FIXTURE-MANIFEST.sha256',4))==4 and set(x.name for x in P.iterdir())==set(tm)|{'TARGET-FINAL.sha256'} and all(tm[k]==v for k,v in m.items()) and all(tm[k]==v for k,v in tp.items())
assert H(P/'GENERIC-PILOT.json')==g['pilot_sha'] and (P/'GENERIC-PILOT.json').stat().st_size==g['pilot_bytes'] and pre['checker.py']==a['checker_sha'] and pre['SOURCE-REVIEW.md']==a['review_sha'] and pre['OWNERSHIP.json']==a['ownership_sha'] and pre['POSTCLAIM-AUDIT.json']==a['audit'] and r['authorization_sha']==H(P/'AUTH-GENERIC.json')
actor=J(R/'GENERIC-ACTOR-OBSERVED.json');assert x['actor_sha']==actor['controller_sha']==H(pathlib.Path('/tmp/HEG3D-four-production-recovery-root-controller-active-v1.py')) and x['disposition_sha']==actor['disposition_sha']==H(R/'GENERIC-DISPOSITION.json') and actor['status']=='PASS' and actor['exit_code']==0 and actor['guard_stop']is None and actor['remaining_processes']==[] and r['exit_code']==0 and r['guard_stop']is None
print('native',H(R/'GENERIC-NATIVE.json'),'root',H(P/'GENERIC-root-receipt.json'),'actor',H(R/'GENERIC-ACTOR-OBSERVED.json'))

a2=J(P/'AUTH-TARGET.json');n2=J(R/'TARGET-NATIVE.json');r2=J(R/'TARGET-root-receipt.json');t2=J(X/'A-TARGET-DIRECT-NATIVE.json');actor2=J(R/'TARGET-ACTOR-OBSERVED.json');z=J(P/'TARGET.json');ad=J(P/'TARGET-ADMISSION.json');disp=J(R/'TARGET-DISPOSITION.json')
clk=('start_ns','start_mono_ns','hard_ns','hard_mono_ns','combined_start_ns','combined_start_mono_ns','combined_hard_ns','combined_hard_mono_ns')
assert H(X/'A-TARGET-DIRECT-NATIVE.json')=='f8d5013b6026f67822710489e4317a23f9e9b34790a00f8e90db99d8d28d1f45'
assert all(a2[k]==n2[k]==r2[k]==t2['clock'][k]==ad[k]for k in clk) and all(a2[k]==a[k]for k in clk[4:]) and all(a2[k]==a[k]for k in ('audit','claim_commit','claim_git','lane','cpu','checker_sha','ownership_sha','review_sha')) and a2['status']=='AUTHORIZED-TARGET-ONCE'
assert a2['hard_ns']-a2['start_ns']==a2['hard_mono_ns']-a2['start_mono_ns']==180*10**9 and a2['combined_hard_ns']-a2['combined_start_ns']==a2['combined_hard_mono_ns']-a2['combined_start_mono_ns']==900*10**9
assert a2['generic_final_sha']==H(P/'GENERIC-FINAL.sha256') and a2['generic_review_sha']==H(P/'GENERIC-REVIEW.md')=='01326a71078026f1f14467bdedb887d1ceaf960b36ebf8d9f95be5fe431d74ab' and a2['target_admission_sha']==H(P/'TARGET-ADMISSION.json') and ad['status']=='QUALIFIED-BOTH' and ad['prior_target'] is None
assert ad['generics']['A']['native_sha']==H(R/'GENERIC-NATIVE.json') and ad['generics']['A']['root_receipt_sha']==H(P/'GENERIC-root-receipt.json') and ad['generics']['A']['review_sha']==H(P/'GENERIC-REVIEW.md') and ad['generics']['A']['final_sha']==H(P/'GENERIC-FINAL.sha256') and ad['generics']['A']['qualification_ns']==q
for v in ad['generics'].values():
 assert v['status']=='PASS' and 0<v['qualification_ns']<180*10**9 and 0<v['elapsed_ns']<90*10**9 and v['hard_ns']-v['start_ns']==v['hard_mono_ns']-v['start_mono_ns']==90*10**9 and v['observed_exit_epoch_ns']<v['hard_ns'] and v['observed_exit_monotonic_ns']<v['hard_mono_ns'] and v['observed_exit_epoch_ns']<a2['start_ns'] and v['observed_exit_monotonic_ns']<a2['start_mono_ns']
assert min(a2['combined_hard_ns']-a2['start_ns'],a2['combined_hard_mono_ns']-a2['start_mono_ns'])>=450*10**9 and min(a2['combined_hard_ns']-a2['start_ns'],a2['combined_hard_mono_ns']-a2['start_mono_ns'])>q+ad['generics']['B']['qualification_ns']+90*10**9
assert n2['native_exit']==t2['exit_code']==actor2['exit_code']==0 and all(x['status']=='PASS' for x in(n2,r2,t2,actor2,z)) and all(x['guard_stop']is None and x['remaining_processes']==[]for x in(n2,t2,actor2))
assert a2['start_ns']<=n2['launch_epoch_ns']<=n2['observed_exit_epoch_ns']<=t2['observed_exit_epoch_ns']<a2['hard_ns'] and a2['start_mono_ns']<=n2['launch_mono_ns']<=n2['observed_exit_monotonic_ns']<=t2['observed_exit_monotonic_ns']<a2['hard_mono_ns'] and min(a2['hard_ns']-n2['launch_epoch_ns'],a2['hard_mono_ns']-n2['launch_mono_ns'])>q
assert 0<n2['native_cpu_s']<180 and 0<t2['native_cpu_s']<180 and n2['samples']==n2['proc_samples']>0 and t2['samples']>0 and max(n2['peak_AS'],n2['peak_RSS'],n2['aggregate_HWM'],t2['peak_AS_bytes'],t2['peak_RSS_bytes'],t2['wait4_HWM_bytes']+t2['root_parent_HWM_bytes'])<256*2**20 and max(n2['peak_scratch'],t2['peak_owned_bytes'])<28*2**20
assert n2['auth_sha']==r2['authorization_sha']==H(P/'AUTH-TARGET.json') and n2['prelock_sha']==a2['prelock_sha']==H(P/'PRELOCK-TARGET.sha256') and n2['stderr_sha']==H(P/'TARGET.stderr') and n2['stdout_sha']==H(P/'TARGET.stdout') and (P/'TARGET.stderr').read_bytes()==b'' and n2['monitor_sha']==r2['monitor_sha']==H(R/'TARGET-MONITOR.jsonl')
assert r2['native_sha']==H(R/'TARGET-NATIVE.json') and r2['result_sha']==H(P/'TARGET.json') and r2['final_sha']==H(P/'TARGET-FINAL.sha256') and actor2['disposition_sha']==t2['disposition_sha']==H(R/'TARGET-DISPOSITION.json') and actor2['controller_sha']==t2['actor_sha']==x['actor_sha']
assert t2['monitor_sha']==H(X/'A-TARGET-MONITOR.jsonl') and t2['stdout_sha']==H(X/'A-TARGET.stdout') and t2['stderr_sha']==H(X/'A-TARGET.stderr')
rs=J(P/'ROSTER.json');ls={v['instance']:v for v in csv.DictReader((P/'CURRENT-LOWER.csv').open())};up=(P/'CURRENT-UPPER.md').read_text()
assert len(rs)==len(z['rows'])==z['qualified_count']==4 and z['audit']==a['audit'] and z['claim_commit']==a['claim_commit'] and z['lane']=='A' and z['phase']=='target'
negcount=0
for i,(rr,y) in enumerate(zip(rs,z['rows'])):
 f=P/f'ROW-{i}.json';v=J(f);b=(P/f'SOURCE-{i}-main.json').read_bytes();o=json.loads(b,parse_float=Decimal)
 assert b==(P/f'SOURCE-{i}-pin.json').read_bytes() and len(b)==rr['bytes'] and git(b)==rr['git']==v['source_git'] and sha(b)==rr['sha']==v['source_sha']
 assert o['model']=='HEG3D' and o['lattice']==rr['lattice']==v['lattice'] and o['params']==rr['params'] and o['n_sites']==rr['N']==v['N'] and o['boundary']==rr['boundary']==v['boundary']=='P' and o['instance_id']==rr['id']==v['id']==y['id'] and v['id'] not in up and rr['plan']=='new_fixed_trial'
 assert F(str(o['params']['rs']))==F(v['rs']) and o['params']['twist']==v['twist']=='Gamma' and o['params']['N_up']==v['N_up'] and o['params']['N_dn']==v['N_dn']
 l=ls[v['id']];assert l['proof_key']==rr['lower_key'] and F(l['physical_lower_exact'])==F(rr['lower'])==F(v['active_lower']) and F(l['storage_total_lower_exact'])==F(rr['raw_lower'])==F(v['raw_lower']) and int(l['storage_per_physical_factor'])==v['factor']==v['N']
 assert y=={'id':v['id'],'bytes':f.stat().st_size,'row_sha':H(f),**{k:v[k]for k in ('upper_total','upper_physical','status','negative')}} and v['status']=='PASS'
 assert f.stat().st_size<=g['row_cap'];negcount+=v['negative'];row(v)
assert negcount==z['negative_count']
print('TARGET PASS all4; signs',negcount,'negative; final',H(P/'TARGET-FINAL.sha256'),'native',H(R/'TARGET-NATIVE.json'),'root',H(R/'TARGET-root-receipt.json'),'actor',H(R/'TARGET-ACTOR-OBSERVED.json'),'direct',H(X/'A-TARGET-DIRECT-NATIVE.json'))
