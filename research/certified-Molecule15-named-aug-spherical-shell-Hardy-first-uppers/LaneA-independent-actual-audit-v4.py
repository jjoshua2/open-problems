import json,hashlib,csv,io,math,re,itertools
from fractions import Fraction as F
from pathlib import Path
T=Path('/tmp');K='Molecule15-named-aug-spherical-shell-Hardy-first-upper';S=K+'-LaneA';D=T/(S+'-actual-20270102');R=T/(S+'-native-20270102');Z=T/(S+'-actual-seal-20270102');C=T/(S+'-native-config.json');COMMON=T/(K+'-COMMON-CLOCK.json')
sha=lambda b:hashlib.sha256(b).hexdigest()
git=lambda b:hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def read(p):return p.read_bytes()
def can(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=True,allow_nan=False)+'\n').encode()
def obj(p,canonical=True):
 b=read(p);x=json.loads(b)
 if canonical:assert b==can(x)
 return x
def man(p):
 out={}
 for l in read(p).decode().splitlines():
  h,k=l.split('  ');assert re.fullmatch('[0-9a-f]{64}',h) and k not in out;out[k]=h
 return out
def seal(p,d,h,n):
 assert sha(read(p))==h;a=man(p);assert len(a)==n and set(a)=={x.name for x in d.iterdir()} and all(sha(read(d/k))==v for k,v in a.items());return a
s=seal(Z/'STAGE-SHA256.txt',D,'c6d17c8c31e5a21bf39d09cbd2161232b641a4cf6563b38507c289aa0d3fe5e5',85)
n=seal(Z/'NATIVE-SHA256.txt',R,'c44d4f019669fc20dba0b13c391fb749a097d5f8d8970e077ee34fc06a294226',4)
assert s['TARGET.json']=='026f45c8013f3f11ed8142ff5389dc4d3ac65f6889ea3a2688853dcd10d28354' and n['NATIVE.json']=='3c10534a68daba4b9b4211f0fd226b2e56dce519b534737f4507b89c5a06458e'
a=obj(D/'AUTH.json');c=obj(C);v=obj(R/'NATIVE.json');co=obj(COMMON);g=obj(D/'GENERIC.json');p=obj(D/'GENERIC-PILOT.json');t=obj(D/'TARGET.json')
assert v['native_exit']==0 and v['status']=='PASS' and v['guard_stop'] is None and v['remaining_processes']==v['residue_observed']==[] and v['cleanup_kills']==0 and v['cpu']==3 and v['prior_a_pin_sha'] is None
assert v['auth_sha']==s['AUTH.json'] and v['prelock_sha']==s['PRELOCK.sha256'] and v['config_sha']==sha(read(C)) and v['common_clock_sha']==sha(read(COMMON)) and v['monitor_sha']==n['monitor.jsonl'] and v['stdout_sha']==n['native.stdout'] and v['stderr_sha']==n['native.stderr'] and read(R/'native.stderr')==b''
assert v['command']==c['command'] and c['release_sha']==v['release_sha'] and c['common_clock_sha']==v['common_clock_sha'] and all(sha(read(Path(k)))==h for k,h in c['support_hashes'].items())
cap=128<<20;assert 0<v['native_cpu_s']<=120 and v['aggregate_hwm_bound_bytes']==v['parent_hwm_bytes']+v['wait4_hwm_bytes']<cap
for k in ['start_ns','start_mono_ns','hard_ns','hard_mono_ns']:assert a[k]==c[k]==v['original_'+k]
assert v['original_start_ns']==co['combined_start_ns']==1798916845960726803 and v['original_start_mono_ns']==co['combined_start_mono_ns'] and co['combined_hard_ns']==1798917445960726803
assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==120*10**9 and co['combined_hard_ns']-co['combined_start_ns']==co['combined_hard_mono_ns']-co['combined_start_mono_ns']==600*10**9
assert a['start_ns']<=v['launch_epoch_ns']<v['finish_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=v['launch_mono_ns']<v['finish_mono_ns']<a['hard_mono_ns']
mon=[json.loads(l)for l in read(R/'monitor.jsonl').splitlines()];assert len(mon)==v['samples']==v['limit_samples']==47
for r in mon:
 assert len(r['tree'])==2 and r['direct_birth']==v['direct_birth'] and r['exec_identity']==v['exec_identity']
 assert 0<r['as_bytes']==sum(x[2]for x in r['tree'])<=cap and 0<r['rss_bytes']==sum(x[3]for x in r['tree'])<cap and all(min(x)>0 for x in r['tree'])
 assert all(z['affinity']==[3] and z['limits']==[[cap,cap],[120,120],[16<<20,16<<20],[0,0]] for z in r['limits_by_pid'].values())
 assert a['start_ns']<=r['epoch_ns']<v['finish_epoch_ns'] and a['start_mono_ns']<=r['mono_ns']<v['finish_mono_ns'] and r['owned_bytes']<14<<20
assert all(y['mono_ns']>z['mono_ns'] for z,y in zip(mon,mon[1:])) and max(z['as_bytes']for z in mon)<=v['peak_observed_AS_bytes'] and max(z['rss_bytes']for z in mon)<=v['peak_observed_RSS_bytes']
external=sum(q.stat().st_size for q in R.iterdir())+C.stat().st_size+COMMON.stat().st_size+sum(Path(k).stat().st_size for k in c['support_hashes'])+(T/(K+'-direct-native-monitor-active-v1.py')).stat().st_size+(T/'Molecule15-Hardy-common62-manifest.sha256').stat().st_size
assert external<=4<<20 and sum(q.stat().st_size for q in D.iterdir())+external<14<<20
pre=man(D/'PRELOCK.sha256');common=man(T/'Molecule15-Hardy-common62-manifest.sha256');assert len(pre)==65 and len(common)==62 and all(s[k]==h for k,h in pre.items()) and all(pre[k]==h for k,h in common.items())
assert pre['checker.py']=='7ea36ecd28527f83cb61b15192295f2eeec911e730d81c7071b2382c43932cca' and pre['SOURCE-REVIEW.md']=='a591d7a2ffc41890cfdcc228a1e2611282e5f30e8cae00e5aa40a2e2aee800fd'
own=obj(D/'OWNERSHIP.json');assert own['stage']==D.name and own['lane']=='A' and own['cpu']==3 and a['checker_sha']==pre['checker.py'] and a['ownership_sha']==pre['OWNERSHIP.json']
assert all(x['status']=='PASS' and x['lane']=='A' and x['scope']==K and x['claim_commit']==a['claim_commit'] and x['audit']==a['audit'] for x in (g,p,t))
controls=[];names=[]
for line in read(D/'CONTROL-ROSTER.tsv').decode().splitlines():
 i,h,z=line.split('\t');names.append(h);assert int(i)==len(names)
 for x in z.split(','):
  case,exp=x.split(':');controls.append(dict(group=h,case=case,expected=exp,actual=exp,status='PASS'))
assert len(names)==38 and len(controls)==140 and p['control_receipts']==controls and g['controls']==[dict(group=h,status='PASS')for h in names]
assert len(p['static_receipts'])==65 and {r['role']for r in p['static_receipts']}==set(pre)
for r in p['static_receipts']:assert r['read_hash_ns']>0 and r['parse_ns']>=0 and r['sha256']==pre[r['role']] and r['bytes']==(D/r['role']).stat().st_size
assert g['pilot_sha']==s['GENERIC-PILOT.json'] and g['pilot_bytes']==(D/'GENERIC-PILOT.json').stat().st_size
assert g['qualification_ns']==2*(g['static_ns']+15*max(q['ingress_ns']+q['proof_ns']+q['writer_ns']for q in g['pilots']))+5*10**9 and g['elapsed_ns']+g['qualification_ns']<120*10**9
base=sum((D/k).stat().st_size for k in {*pre,'PRELOCK.sha256','AUTH.json','GENERIC.json','GENERIC-PILOT.json'})
assert g['projection_base_bytes']==base and g['external_allowance_bytes']==4<<20 and g['projected_bytes']==base+(4<<20)+15*65536+262144<14<<20
ro=obj(D/'ROSTER.json');lo={x['instance']:x for x in csv.DictReader(io.StringIO(read(D/'CURRENT-LOWER.csv').decode()))};upper=read(D/'CURRENT-UPPER.md').decode().splitlines()
assert git(read(D/'CURRENT-LOWER.csv'))=='2ebd82f75e14dd9e11dc54b911668bcadc3f9643' and git(read(D/'CURRENT-UPPER.md'))=='60911134288a3726b693c000ebf365bbde63de69'
def receipt(b):return dict(bytes=len(b),sha256=sha(b),git=git(b))
def lex(b,el):
 ls=b.decode('ascii').splitlines(keepends=True);assert ls[0].strip()=='spherical';i=next(i for i,x in enumerate(ls) if x.split()==[el,'0']);j=next(j for j in range(i+1,len(ls))if ls[j].strip()=='****');body=''.join(ls[i:j]).encode()
 q=[x.split() for x in ls[i+1:j] if x.strip() and not x.lstrip().startswith('!')];i=0;rows=[]
 while i<len(q):
  l,n,w=q[i];n=int(n);rows.append((l,w,q[i+1:i+1+n]));i+=n+1
 a=[];cnt=[];ind=[]
 for l in 'SPDF':
  ix=[i for i,(k,w,z) in enumerate(rows) if k==l and len(z)==1];cnt.append(len(ix));j=ix[-1];k,w,z=rows[j];assert F(w)==1 and z[0][1]=='1.0000000';ind.append(j);a.append(dict(l=len(a),ordinal=j,token=z[0][0],coeff=z[0][1]))
 return a,dict(section_bytes=len(body),section_sha=sha(body),section_git=git(body),singleton_counts=cnt,ordinals=ind)
# Independent interval bounds: atan(1/2)+atan(1/3)=pi/4; positive rational bracket
# from alternating series 450 terms, dyadic-independent root via integer isqrt at 384 bits.
def atan(q):
 N=450;s=sum((F((-1)**k,(2*k+1)*q**(2*k+1))for k in range(N)),F(0));return s,s+F(1,(2*N+1)*q**(2*N+1))
a0,b0=atan(2),atan(3);PI=(4*(a0[0]+b0[0]),4*(a0[1]+b0[1]))
B=1<<384
def rt(l,h=None):
 if h is None:h=l
 x=math.isqrt((l*B*B).numerator//(l*B*B).denominator);y=math.isqrt((h*B*B).numerator//(h*B*B).denominator);return F(x,B),F(y+(F(y*y,B*B)<h),B)
def iv(z):assert len(z)==2 and z==[str(F(x))for x in z];return tuple(F(x)for x in z)
def encl(a,b):assert a[0]<=b[0]<=b[1]<=a[1]
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sumv(v):
 v=list(v);return tuple(sum((x[i]for x in v),F(0))for i in (0,1))
def scale(c,z):return (c*z[0],c*z[1]) if c>=0 else (c*z[1],c*z[0])
def checkrow(v,raw,named,parent,expected=None,syn=False):
 o=json.loads(raw,parse_float=F);pa=o['params'];N=o['n_electrons'];k=pa['N_up'];assert v['N']==N==2*k and v['N_up']==v['N_dn']==pa['N_dn']==k and v['id']==o['instance_id'] and v['basis']==pa['basis'] and v['factor']==N and v['source_git']==git(raw) and v['source_sha']==sha(raw) and v['status']=='PASS'
 Zmap={'H':1,'Li':3,'C':6,'N':7,'O':8};geo=[dict(el=x['el'],Z=x['Z'] if syn else Zmap[x['el']],r=[str(F(u))for u in x['r']])for x in pa['geometry']];assert geo==v['geometry'] and sum(x['Z']for x in geo)==N
 ci=max(range(len(geo)),key=lambda i:geo[i]['Z']);z=geo[ci]['Z'];assert v['center_index']==ci and v['center_Z']==z
 a,rn=lex(named,geo[ci]['el']);b,rp=lex(parent,geo[ci]['el']);assert [x['token']for x in a]==[x['token']for x in b] and v['selected_shells']==a and v['proof']['sections']=={'named':rn,'parent':rp}
 p=v['proof'];encl(iv(p['pi']),PI)
 angular=[[l,m]for l in range(4)for m in range(-l,l+1)]
 assert p['angular']==angular and v['orbitals']==angular[:k] and p['occupied']==[list(range(k))]*2 and v['spin_census']==[k,k] and p['norm']=='1' and p['pure_singlet'] is True and p['gram']==[[int(i==j)for j in range(k)]for i in range(k)]
 ts=[];vs=[];hs=[]
 for l,x in enumerate(a):
  al=F(x['token']);ti=F(2*l+3,2)*al
  c0=F(2)
  for j in range(1,l+1):c0*=F(2*j,2*j+1)
  vi=scale(-z*c0,rt(2*al/PI[1],2*al/PI[0]));hi=rt(8*ti)
  sh=p['shells'][l];assert sh['l']==l and F(sh['alpha'])==al and F(sh['t'])==ti and F(sh['gamma_rational'])==c0
  encl(iv(sh['attraction']),vi);encl(iv(sh['hardy']),hi);ts.append(ti);vs.append(vi);hs.append(hi)
 spins=[[s,i,*angular[i]]for s in range(2)for i in range(k)];assert p['spin_orbitals']==spins
 pairs=[[i,j]for i in range(N)for j in range(i+1,N)];assert p['pairs']==[[i,j,spins[i][2],spins[j][2]]for i,j in pairs]
 assert p['exchange']==dict(positive_direct_included=True,exchange_nonnegative=True,omitted_same_spin=[x for x in pairs if x[0]//k==x[1]//k],subtracted_opposite_spin=[])
 assert p['remote_attraction']==[dict(index=i,charge=x['Z'],sign='nonpositive',omitted=True)for i,x in enumerate(geo)if i!=ci] and p['envelope_only'] is True
 T=(sum(ts[x[2]]for x in spins),)*2;V=sumv(vs[x[2]]for x in spins)
 J=sumv(tuple(min(hs[spins[i][2]][h],hs[spins[j][2]][h])for h in (0,1))for i,j in pairs)
 np=[[i,j]for i in range(len(geo))for j in range(i+1,len(geo))];assert [x['pair']for x in p['nuclear_pairs']]==np
 nn=[]
 for row,(i,j) in zip(p['nuclear_pairs'],np):
  a,b=geo[i],geo[j];d=sum((F(x)-F(y))**2 for x,y in zip(a['r'],b['r']));c=a['Z']*b['Z'];l,u=rt(d);assert F(row['distance2'])==d>0 and row['charge_product']==c
  term=(c/u,c/l);encl(iv(row['interval']),term);nn.append(term)
 W=sumv(nn);E=sumv([T,V,J,W])
 for key,x in zip(['kinetic_interval','center_attraction_interval','pair_upper_interval','nuclear_interval','envelope_interval'],[T,V,J,W,E]):
  recorded=iv(v[key]);assert recorded[0]<=x[0]<=x[1]<=recorded[1],(v['id'],key,float(recorded[0]-x[0]),float(x[1]-recorded[1]))
 ev=iv(v['envelope_interval']);assert ev[1]-ev[0]<=F(1,10**8);u=F(math.ceil(ev[1]*10**9),10**9);assert F(v['upper_total'])==u and F(v['upper_physical'])==u/N and v['negative'] is (u<0) and F(v['raw_lower'])==N*F(v['active_lower'])<=u
 if expected:
  assert v['active_lower']==expected['physical_lower_exact'] and v['raw_lower']==expected['storage_total_lower_exact'] and git(raw)==expected['git'] and sha(raw)==expected['sha256']
 return len(pairs),len(np),u
fm=obj(D/'FIXTURE-METADATA.json');pairs=0;nuc=0
for i,(q,r,f) in enumerate(zip(g['pilots'],p['records'],fm['fixtures'])):
 assert r['index']==q['index']==i and all(q[x]>0 for x in ['ingress_ns','proof_ns','writer_ns','temp_writer_ns']) and q['writer_ns']==q['temp_writer_ns']+g['pilot_writer_ns']
 v0=r['row'];b=can(v0);assert len(b)==q['row_bytes']<=65536 and sha(b)==q['row_sha'] and r['source_roles']==f['roles'] and r['section_receipts']==v0['proof']['sections']
 for n,h in f['roles'].items():assert receipt(read(D/n))==h
 prefix=f'SYNTH-{i}';raw=read(D/(prefix+'-main.json'));named=read(D/(prefix+'-named-main.gbs'));parent=read(D/(prefix+'-parent-main.gbs'))
 assert raw==read(D/(prefix+'-pin.json')) and named==read(D/(prefix+'-named-pin.gbs')) and parent==read(D/(prefix+'-parent-pin.gbs'))
 n,m,_=checkrow(v0,raw,named,parent,syn=True);print('synthetic',i,n,m,'PASS')
assert len(ro)==len(t['rows'])==15 and t['qualified_count']==15 and t['negative_count']==0
for i,(e,y,r) in enumerate(zip(ro,t['rows'],p['source_receipts'])):
 raw=read(D/f'SOURCE-{i}-main.json');assert raw==read(D/f'SOURCE-{i}-pin.json') and len(raw)==e['bytes'] and e['instance'] not in [u.split('|')[1].strip()for u in upper if u.startswith('|')]
 assert all(lo[e['instance']][k]==e[k]for k in ['physical_lower_exact','storage_total_lower_exact','storage_per_physical_factor'])
 kind='5Z' if e['basis'].endswith('5Z') else 'QZ';v0=obj(D/f'ROW-{i}.json');nn,mm,u=checkrow(v0,raw,read(D/f'BASIS-NAMED-{kind}.gbs'),read(D/f'BASIS-PARENT-{kind}.gbs'),expected=e);pairs+=nn;nuc+=mm
 assert r==dict(id=v0['id'],source_git=v0['source_git'],source_sha=v0['source_sha'],sections=v0['proof']['sections'])
 assert y==dict(id=v0['id'],row_sha=s[f'ROW-{i}.json'],bytes=(D/f'ROW-{i}.json').stat().st_size,status='PASS',upper_total=v0['upper_total'],upper_physical=v0['upper_physical']) and u>=0
 print('target',i,e['instance'],nn,mm,'PASS')
print('PASS independent A actual',len(t['rows']),'target rows',pairs,'electron pairs',nuc,'nuclear pairs; 38/140 controls, Q=',g['qualification_ns'],'actual external bytes',external)
