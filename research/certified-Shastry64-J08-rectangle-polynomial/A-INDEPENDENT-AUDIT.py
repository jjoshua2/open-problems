import json,hashlib,itertools,collections,math,tarfile,io,csv,re,os,stat
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal
T=Path('/tmp');stem='Shastry64-J08-rectangle-polynomial';S=T/(stem+'-LaneA-actual-20270102');NAT=T/(stem+'-LaneA-native-20270102');X=T/(stem+'-source-activation-20270102');CFG=T/(stem+'-LaneA-native-config.json');M=T/(stem+'-common-source-20270102-manifest.sha256')
def sha(b):return hashlib.sha256(b).hexdigest()
def H(p):return sha(p.read_bytes())
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def J(p):return json.loads(p.read_bytes())
def C(v):return (json.dumps(v,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def manifest(p):
 d={}
 for l in p.read_text().splitlines():
  a,b=l.split('  ');assert b not in d and len(a)==64;d[b]=a
 assert list(d)==sorted(d)
 return d
base=manifest(M);locked=manifest(S/'PRELOCK.sha256');assert len(base)==28 and len(locked)==31 and set(locked)==set(base)|{'checker.py','SOURCE-REVIEW.md','OWNERSHIP.json'}
for k,v in locked.items():assert H(S/k)==v and (S/k).is_file() and not (S/k).is_symlink()
assert all(locked[k]==v for k,v in base.items())
assert set(p.name for p in S.iterdir())==set(locked)|{'AUTH.json','PRELOCK.sha256','GENERIC-PILOT.json','GENERIC.json','TARGET.json'}
assert H(S/'checker.py')=='dec2a01bdf1ad5f1ec7510b0794a3bc69b47b4a917920561cda6b342702b56c2'
assert H(S/'SOURCE-REVIEW.md')=='37803ce82b74249bf73ef6372be30229029fa4f4bb1026803756ab5474d9f975'
a=J(S/'AUTH.json');o=J(S/'OWNERSHIP.json');n=J(NAT/'NATIVE.json');c=J(CFG);release=J(X/'RELEASE-A.json')
assert release['active']==H(S/'checker.py') and release['source_review']==H(S/'SOURCE-REVIEW.md')
assert release['disabled']==H(X/'A-hard-disabled.py') and release['activation_review']==H(X/'A-ACTIVATION-REVIEW.md') and release['authorizer_sha']==H(T/(stem+'-authorize-once-active-v2.py')) and release['authorizer_review']==H(X/'AUTHORIZER-SOURCE-REVIEW.md') and release['authorizer_activation_review']==H(X/'AUTHORIZER-ACTIVATION-REVIEW.md')
assert release['monitor_sha']==H(T/'rigorous-direct-native-single-run-monitor-v4.py')
assert o==dict(claim_commit=a['claim_commit'],claim_git=a['claim_git'],audit=a['audit'],common_manifest_sha=a['common_manifest_sha'],lane='A',cpu=4,scope='Shastry64-J08-rectangle-polynomial-finite-tightening',stage=S.name,source_review_sha=H(S/'SOURCE-REVIEW.md'))
assert a['status']=='AUTHORIZED-ONCE' and a['lane']=='A' and a['cpu']==4 and a['checker_sha']==H(S/'checker.py') and a['ownership_sha']==H(S/'OWNERSHIP.json')and a['prelock_sha']==H(S/'PRELOCK.sha256')and a['source_review_sha']==H(S/'SOURCE-REVIEW.md')
assert a['claim_commit']==release['claim_commit'] and a['claim_git']==release['claim_git']==git((S/'CLAIM.md').read_bytes()) and a['audit']==release['audit']==H(S/'POSTCLAIM-AUDIT.json') and a['common_manifest_sha']==release['common_manifest_sha']==H(M)
assert c['duration']==60 and c['cpu']==4 and c['as']==c['rss']==128<<20 and c['scratch']==c['fsize']==16<<20 and c['evidence']==14<<20 and c['stage']==str(S) and c['parent']==str(NAT)
assert c['auth_sha']==n['auth_sha']==H(S/'AUTH.json') and c['prelock_sha']==n['prelock_sha']==H(S/'PRELOCK.sha256') and n['config_sha']==H(CFG)
assert n['status']=='PASS' and n['native_exit']==0 and n['guard_stop'] is None and n['remaining_processes']==[] and n['cpu']==4 and 0<n['native_cpu_s']<60 and n['command']==c['command']
assert c['command']==['/opt/codex/runtimes/codex-primary-runtime/dependencies/python/bin/python3.12','-I','-B','checker.py','--auth','AUTH.json','--auth-sha',H(S/'AUTH.json'),'--prelock','PRELOCK.sha256','--prelock-sha',H(S/'PRELOCK.sha256'),'--root-sentinel','ROOT-AUTHORIZED-ONCE']
for k in ('ns','mono_ns'):
 assert n['original_start_'+k]==c['start_'+k]==a['start_'+k] and n['original_hard_'+k]==c['hard_'+k]==a['hard_'+k] and n['original_hard_'+k]-n['original_start_'+k]==60*10**9
 k2='epoch_ns' if k=='ns' else k
 assert a['start_'+k]<=n['launch_'+k2]<=n['finish_'+k2]<a['hard_'+k]
assert n['monitor_sha']==H(NAT/'monitor.jsonl') and n['stdout_sha']==H(NAT/'native.stdout') and n['stderr_sha']==H(NAT/'native.stderr')
assert (NAT/'native.stdout').stat().st_size==(NAT/'native.stderr').stat().st_size==0
samples=[json.loads(l) for l in (NAT/'monitor.jsonl').read_text().splitlines()]
assert len(samples)==n['samples']==19 and n['aggregate_hwm_bound_bytes']==n['parent_hwm_bytes']+n['wait4_hwm_bytes']<128<<20
assert max(x['as_bytes']for x in samples)==n['peak_observed_AS_bytes']<128<<20 and max(x['rss_bytes']for x in samples)==n['peak_observed_RSS_bytes']<128<<20
assert max(x['owned_bytes']for x in samples)<=n['peak_owned_bytes']<14<<20
for z in samples:
 assert sum(x[2]for x in z['tree'])==z['as_bytes'] and sum(x[3]for x in z['tree'])==z['rss_bytes'] and len(z['tree'])==2 and n['pid'] in [x[0]for x in z['tree']]
 assert a['start_ns']<=z['epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=z['mono_ns']<a['hard_mono_ns']
p=J(S/'GENERIC-PILOT.json');g=J(S/'GENERIC.json');t=J(S/'TARGET.json')
assert p['status']==g['status']==t['status']=='PASS' and p['lane']==g['lane']==t['lane']=='A'
assert g['pilot_sha']==H(S/'GENERIC-PILOT.json') and g['pilot_bytes']==(S/'GENERIC-PILOT.json').stat().st_size and t['generic_sha']==H(S/'GENERIC.json')
assert t['row_sha']==sha(C(t['row'])) and t['row_bytes']==len(C(t['row']))
caps=[x['bytes']for x in g['pilots']];Q=2*(max(x['proof_ns']for x in g['pilots'])+2*max(x['ingress_ns']for x in g['pilots'])+max(x['writer_ns']for x in g['pilots']))+5*10**9
assert Q==g['qualification_ns'] and all(v>0 for q in g['pilots']for k,v in q.items() if k!='index') and g['elapsed_ns']+Q<60*10**9 and t['row_bytes']<=max(caps) and (S/'TARGET.json').stat().st_size<=max(caps)+65536
assert g['projected_bytes']==sum((S/k).stat().st_size for k in locked)+sum((S/k).stat().st_size for k in ('AUTH.json','PRELOCK.sha256','GENERIC-PILOT.json'))+max(caps)+65536<14<<20
assert g['elapsed_ns']<=max(n['finish_epoch_ns']-a['start_ns'],n['finish_mono_ns']-a['start_mono_ns'])
spec=J(S/'CONTROLS.json');ev=p['control_evidence'];assert [x['name']for x in spec]==g['controls']==[x['name']for x in ev] and len(ev)==35
counts=[1,1,1,2,1,1,4,1,2,2,2,2,2,1,4,2,5,1,2,1,2,1,2,1,1,2,3,1,1,1,3,4,5,4,6]
for i,(q,r) in enumerate(zip(spec,ev)):
 assert r['expected']==r['actual']==q['expected'] and r['status']=='PASS' and len(r['subchecks'])==counts[i]
 for j,s in enumerate(r['subchecks']):
  if i in (30,31,32,33,34) and j==0 or i in (17,19):assert s['status']==s['reason']=='ACCEPT'
  else:assert s['status']=='REJECT' and s['reason']==q['expected']
assert sum(counts)==sum(len(z['subchecks'])for z in ev)
# Independent archived class provenance: no historical evaluator or donor state computation.
dp=p['provenance'];raw=(S/'DONOR-independent-audit.tar.gz').read_bytes()
with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz')as tar:
 files={m.name:tar.extractfile(m).read()for m in tar.getmembers()if m.isfile()}
 assert len(files)==len(tar.getmembers())==9
 old={line.split('  ')[1]:line.split('  ')[0]for line in files['SHA256SUMS'].decode().splitlines()}
 assert old==dp['members'] and set(old)==set(files)-{'SHA256SUMS'} and all(sha(files[k])==v for k,v in old.items())
 assert sha(raw)==dp['archive_sha'] and sha(files['SHA256SUMS'])==dp['manifest_sha'] and sha(files['original_class.py'])==H(S/'DONOR-geometry-class-secants.py')
assert all(H(S/k)==v for k,v in dp['roles'].items()) and dp['scope']=='CLASS-GAUGE-DEPENDENCY-ONLY-NO-TDL-UPPER-TRANSFER'
print('custody roles',len(locked),len(list(S.iterdir())),'samples',len(samples),'controls',len(ev),sum(counts),'Q',Q,'projection',g['projected_bytes'])
def checkrow(w,raw,meta,syn):
 assert sha(raw)==w['source_sha']==meta['source_sha'] and git(raw)==w['source_git']==meta['source_git'] and len(raw)==meta['source_bytes']
 z=json.loads(raw,parse_float=Decimal);L=w['L'];N=L*L;j=F(z['params']['J']);assert N==w['Nsites']==z['n_sites'] and z['instance_id']==w['id']==meta['id'] and z['model']=='ShastrySutherland' and z['lattice']=='square' and z['boundary']=='P' and F(z['params']['Jd'])==1 and F(w['J'])==j and w['Jd']=='1'
 coords=[divmod(i,L)for i in range(N)];assert w['coords']==[list(q)for q in coords]
 nn=[];diag=[]
 for u,v in itertools.combinations(range(N),2):
  x,y=coords[u];X,Y=coords[v];dx=(X-x)%L;dy=(Y-y)%L
  if (dx in (1,L-1) and dy==0) or (dy in (1,L-1) and dx==0):nn.append([u,v])
  x0,y0,x1,y1=(x,y,X,Y)if dx==1 else (X,Y,x,y)
  if (x1-x0)%L==1 and y0%2==0 and (y1-y0)%L==(1 if x0%2==0 else L-1):diag.append([u,v])
 assert nn==w['nn'] and diag==w['diag'] and len(nn)==2*N and len(diag)==N//2
 bk=[[None]*8 for _ in range(N//8)];owner={};local={}
 for u,(x,y) in enumerate(coords):
  Y=(y-1)%L;idx=(x//4)*(L//2)+(Y//2);li=4*(Y%2)+x%4
  assert bk[idx][li] is None;bk[idx][li]=u;owner[u]=idx;local[u]=li
 assert bk==w['blocks']
 classes=[];embedded=[[]for _ in bk];IC=[];CC=[]
 for edges,kind,weight in ((nn,'NN',j.numerator),(diag,'DIAG',j.denominator)):
  c=0
  for u,v in edges:
   b,e=owner[u],owner[v];classes.append([u,v,kind,b,e])
   if b==e:embedded[b].append(sorted((local[u],local[v]))+[weight]);c+=1
  IC.append(c);CC.append(len(edges)-c)
 assert classes==w['edge_classes'] and IC==w['proof']['internal_counts'] and CC==w['proof']['cross_counts']
 assert all(sorted(z)==w['local_edges']for z in embedded)
 adj=[set()for _ in coords]
 for u,v in nn:adj[u].add(v);adj[v].add(u)
 tr=sorted([u,v,a]for u,v in diag for a in adj[u]&adj[v]);assert tr==w['triangles'] and len(tr)==N and sorted(a for _,_,a in tr)==list(range(N))
 assert sorted(sorted((q,a))for u,v,a in tr for q in (u,v))==nn
 assert all(len(adj[u]&adj[v])==2 for u,v in diag)
 # Independent action: diagonal Ising signs plus twice weight on antiparallel flip, not swap subtraction.
 es=w['local_edges'];assert w['scale']==4*j.denominator and w['shift']==32 and w['power']==6
 seed=[]
 f={5:2,10:2,3:-1,6:-1,9:-1,12:-1}
 for k in range(256):
  bits=[(k>>u)&1 for u in range(8)]
  am=[]
  for cycle in ((0,1,5,4),(2,3,7,6)):
   code=sum(bits[q]*(2**i)for i,q in enumerate(cycle));am.append(f.get(code,0))
  seed.append(am[0]*am[1])
 assert seed==list(map(int,w['seed'])) and sum(v*v for v in seed)==144
 def apply(v):
  out=[]
  for k in range(256):
   val=0
   for u,z,c in es:
    s=(1 if k&(1<<u) else -1)*(1 if k&(1<<z)else -1)
    val+=s*c*v[k]
    if s==-1:val+=2*c*v[k^((1<<u)|(1<<z))]
   out.append(val)
  return out
 v=seed
 for step in range(7):
  assert v==list(map(int,w['vectors'][step])) and all((x==0 or k.bit_count()==4)and x==v[k^255]for k,x in enumerate(v))
  if step<6:v=[32*x-y for x,y in zip(v,apply(v))]
 kv=apply(v);assert kv==list(map(int,w['Kv']))
 n=sum(x*x for x in v);Q=sum(x*y for x,y in zip(v,kv));assert n>0 and n==int(w['norm'])and Q==int(w['Q'])
 assert [x*x for x in v]==list(map(int,w['proof']['norm_terms'])) and [x*y for x,y in zip(v,kv)]==list(map(int,w['proof']['Q_terms']))
 for i in range(8):
  xx=sum(v[k]*v[k^(1<<i)]for k in range(256));yy=sum((-1 if k&(1<<i)else 1)*v[k]*v[k^(1<<i)]for k in range(256));zz=sum((-1 if k&(1<<i)else 1)*v[k]**2 for k in range(256));assert [xx,yy,zz]==w['proof']['means'][i]==[0,0,0]
 e=F(Q,8*w['scale']*n);u=F(math.ceil(e*10**9),10**9)
 assert F(w['upper_exact'])==e and F(w['upper_physical'])==u and F(w['upper_total'])==4*N*u and w['factor']==4*N
 assert F(w['active_lower'])<=u and F(w['raw_lower'])==4*N*F(w['active_lower'])
 if syn:assert w['class_floor']is None and w['class_exclusion']is False and w['triplet_lower']is None
 else:
  assert u<F(meta['physical_old_upper']) and F(w['class_floor'])==F(-41,100) and w['class_exclusion']==(u<F(-41,100))
  pr=max(F(0),(F(-3,8)-u)/((2*j-1)/2));assert 0<=pr<=1 and F(w['triplet_lower'])==pr
 assert w['status']=='PASS'
 print('row',w['id'],'Nsites',N,'edges',len(nn),len(diag),'tri',len(tr),'norm',n,'Q',Q,'U_exact',e,'U_out',u,'raw',w['upper_total'],'depth',w['class_exclusion'],'triplet',w['triplet_lower'])
for i,rec in enumerate(p['records']):
 assert rec['index']==i and rec['main']==rec['pin'] and rec['main'].encode('ascii')==(S/f'FIXTURE-{i}-main.json').read_bytes()==(S/f'FIXTURE-{i}-pin.json').read_bytes()
 assert g['pilots'][i]['bytes']==len(C(rec['row'])) and rec['source_sha']==sha(rec['main'].encode('ascii')) and rec['source_git']==git(rec['main'].encode('ascii')) and rec['source_bytes']==40960
 assert rec['roster']==J(S/'FIXTURE-ARMOR.json')['fixtures'][i]
 checkrow(rec['row'],rec['main'].encode('ascii'),rec['roster'],True)
r=J(S/'ROSTER.json');raw=(S/'SOURCE-main.json').read_bytes();assert raw==(S/'SOURCE-pin.json').read_bytes()
lower=next(x for x in csv.DictReader((S/'CURRENT-LOWER.csv').read_text().splitlines())if x['instance']==r['id'])
assert F(lower['physical_lower_exact'])==F(r['physical_lower'])==F(t['row']['active_lower']) and F(lower['storage_total_lower_exact'])==F(r['raw_lower'])==F(t['row']['raw_lower']) and int(lower['storage_per_physical_factor'])==r['factor']==256
old=[x.split('|')for x in (S/'CURRENT-UPPER.md').read_text().splitlines()if x.startswith('|')and x.split('|')[1].strip().strip(chr(96))==r['id']]
assert len(old)==1 and F(old[0][2].strip())==F(r['physical_old_upper']) and F(old[0][3].strip())==F(r['raw_old_upper'])
checkrow(t['row'],raw,r,False)
print('PASS all 3 recorded full proofs, source/custody/authority/control/native exact. No checker invocation.')
