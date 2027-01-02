#!/usr/bin/env python3
"""WeightedAF16 B-only independent actual documentary/graph readback. Do not execute before root actual native PASS."""
import pathlib,json,hashlib,stat,csv,io,re,sys,math,itertools
from collections import Counter,defaultdict
from fractions import Fraction as F
from decimal import Decimal
P=pathlib.Path
D=P('/tmp/WeightedAF16-LaneB-actual-20270102');R=P('/tmp/WeightedAF16-LaneB-native-20270102');X=P('/tmp/WeightedAF16-source-activation-20270102');C=P('/tmp/WeightedAF16-LaneB-native-config.json')
CL='9a5ca7882bb716b9aeadc4655f7ac230b086c5be';CG='92e9982bc16782b5131ade18b4c500898dbbdaa4';AUD='7a1fe1effaca45a87dda92e8bac4328fcf452caafcb067911cbf5e854e21e6d4';MAN='a9f6843e1a75ada256d0c554625d7b90aea3ac6b5e98ad0da9297a56e59603c6'
SCOPE='WeightedAF16-finite-Schmidt-covariance-Gibbs-depth';ACTIVE='4252533cbb6f2b0c0f3a90acc5ba90ec10df07ee8263b4a6936271a7271a988a'
H=lambda b:hashlib.sha256(b).hexdigest()
h=lambda p:H(p.read_bytes())
git=lambda b:hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()
def J(p):return json.loads(p.read_bytes())
def rawjson(b):return json.loads(b,parse_float=Decimal)
def canon(v):return (json.dumps(v,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def manifest(p,base):
 b=p.read_bytes();m={}
 for line in b.decode().splitlines():
  k,n=line.split('  ');assert P(n).name==n and n not in m and re.fullmatch('[0-9a-f]{64}',k) and h(base/n)==k;m[n]=k
 assert b==''.join(m[n]+'  '+n+'\n'for n in sorted(m)).encode()
 return m
co=manifest(P('/tmp/WeightedAF16-common-source-20270102-manifest.sha256'),D);pre=manifest(D/'PRELOCK.sha256',D)
assert len(co)==60 and len(pre)==63 and set(pre)==set(co)|{'checker.py','SOURCE-REVIEW.md','OWNERSHIP.json'} and all(pre[k]==v for k,v in co.items())
assert h(P('/tmp/WeightedAF16-common-source-20270102-manifest.sha256'))==MAN
assert set(p.name for p in D.iterdir())==set(pre)|{'AUTH.json','PRELOCK.sha256','GENERIC-PILOT.json','GENERIC.json','TARGET.json'}|{f'ROW-{i}.json'for i in range(16)} and len(list(D.iterdir()))==84
assert all(stat.S_ISREG(p.lstat().st_mode)and p.lstat().st_nlink==1 for p in D.iterdir())
auth=J(D/'AUTH.json');own=J(D/'OWNERSHIP.json');n=J(R/'NATIVE.json');cfg=J(C);rel=J(X/'RELEASE-B.json')
assert auth['status']=='AUTHORIZED-ONCE' and auth['lane']==cfg['lane']==rel['lane']=='B' and auth['cpu']==cfg['cpu']==n['cpu']==4 and auth['claim_commit']==cfg['claim_commit']==rel['claim_commit']==CL and auth['claim_git']==cfg['claim_git']==rel['claim_git']==CG and auth['audit']==cfg['audit']==rel['audit']==AUD and auth['common_manifest_sha']==cfg['common_manifest_sha']==rel['common_manifest_sha']==MAN
assert auth['checker_sha']==rel['active']==pre['checker.py']==ACTIVE and auth['source_review_sha']==rel['source_review']==pre['SOURCE-REVIEW.md'] and auth['ownership_sha']==pre['OWNERSHIP.json']
assert own==dict(claim_commit=CL,claim_git=CG,audit=AUD,common_manifest_sha=MAN,lane='B',cpu=4,scope=SCOPE,stage=D.name,source_review_sha=pre['SOURCE-REVIEW.md'])
assert n['status']=='PASS' and n['native_exit']==0 and n['guard_stop'] is None and n['remaining_processes']==n['residue_observed']==[] and n['cleanup_kills']==0
assert cfg['release_sha']==n['release_sha']==h(X/'RELEASE-B.json') and n['auth_sha']==cfg['auth_sha']==h(D/'AUTH.json') and n['prelock_sha']==cfg['prelock_sha']==auth['prelock_sha']==h(D/'PRELOCK.sha256') and n['config_sha']==h(C)
assert cfg['support_hashes'] and all(h(P(k))==v for k,v in cfg['support_hashes'].items())
assert n['python_sha']==cfg['python_sha']==h(P(cfg['command'][0])) and n['command']==cfg['command'] and cfg['command'][1:]==['-I','-B','checker.py','--auth','AUTH.json','--auth-sha',h(D/'AUTH.json'),'--prelock','PRELOCK.sha256','--prelock-sha',h(D/'PRELOCK.sha256'),'--root-sentinel','ROOT-AUTHORIZED-ONCE']
ps0=P(cfg['command'][0]).stat();assert n['exec_identity']==[ps0.st_dev,ps0.st_ino]
assert cfg['stage']==str(D) and cfg['parent']==str(R) and cfg['duration']==60 and [cfg[k]for k in ('as','rss','fsize','scratch','evidence')]==[128<<20,128<<20,16<<20,16<<20,14<<20]
for k in ('start_ns','hard_ns','start_mono_ns','hard_mono_ns'):assert auth[k]==cfg[k]==n['original_'+k]
assert auth['hard_ns']-auth['start_ns']==auth['hard_mono_ns']-auth['start_mono_ns']==60*10**9
assert auth['start_ns']<=n['launch_epoch_ns']<n['finish_epoch_ns']<auth['hard_ns'] and auth['start_mono_ns']<=n['launch_mono_ns']<n['finish_mono_ns']<auth['hard_mono_ns']
assert 0<n['native_cpu_s']<60 and 0<n['aggregate_hwm_bound_bytes']<128<<20 and n['wait4_hwm_bytes']+n['parent_hwm_bytes']<=n['aggregate_hwm_bound_bytes']
assert max(n['peak_observed_AS_bytes'],n['peak_observed_RSS_bytes'])<=128<<20 and n['peak_owned_bytes']<14<<20
assert set(p.name for p in R.iterdir())=={'native.stdout','native.stderr','monitor.jsonl','NATIVE.json'}
assert n['stdout_sha']==h(R/'native.stdout') and n['stderr_sha']==h(R/'native.stderr') and n['monitor_sha']==h(R/'monitor.jsonl') and (R/'native.stderr').stat().st_size==0
lim=dict(limits=[[128<<20,128<<20],[60,60],[16<<20,16<<20],[0,0]],affinity=[4])
assert n['parent_limits']==lim
monitor=[json.loads(l)for l in (R/'monitor.jsonl').read_text().splitlines()];assert len(monitor)==n['samples']==n['limit_samples']>0
for z in monitor:
 tree=z['tree'];assert len(tree)==2 and all(x[2]>0 and x[3]>0 for x in tree)and len({x[0]for x in tree})==2 and any(x[:2]==[n['pid'],n['direct_birth']]for x in tree)
 assert z['direct_birth']==n['direct_birth'] and z['exec_identity']==n['exec_identity'] and z['limits_by_pid']=={str(x[0]):lim for x in tree}
 assert z['as_bytes']==sum(x[2]for x in tree)<=n['peak_observed_AS_bytes'] and z['rss_bytes']==sum(x[3]for x in tree)<=n['peak_observed_RSS_bytes'] and z['owned_bytes']<=n['peak_owned_bytes']
 assert n['launch_epoch_ns']<=z['epoch_ns']<n['finish_epoch_ns'] and n['launch_mono_ns']<=z['mono_ns']<n['finish_mono_ns']
assert [z['mono_ns']for z in monitor]==sorted(z['mono_ns']for z in monitor)
roster=rawjson((D/'ROSTER.json').read_bytes());archive={}
for x in roster['archive']:
 b=(D/x['role']).read_bytes();z=dict(git=git(b),sha=H(b),bytes=len(b));assert z=={k:x[k]for k in z};archive[x['role']]=z
assert len(archive)==12
g=J(D/'GENERIC.json');pil=J(D/'GENERIC-PILOT.json');target=J(D/'TARGET.json')
# The fixed named controls are source constants, not an extra common file.
names='SOURCE_TWIN SOURCE_DIGEST SOURCE_BYTES MODEL LATTICE BOUNDARY SIZE COUPLING SYNTHETIC_SCOPE FACTOR ARCHIVE_ROLE ARCHIVE_DIGEST LEDGER_LINE STALE_UPPER OPEN_CHAIN PERIODIC_CHAIN EDGE_DUPLICATE EDGE_OMISSION EDGE_WEIGHT FOURIER_LOW FOURIER_EQUAL FOURIER_HIGH SPECTRAL_FALSE CLASS_INTERIOR CLASS_CONTINUITY SCHMIDT_COVARIANCE NONBONDED_MIXTURE TETRA_DUPLICATE TETRA_OMISSION TETRA_WRAP MATCH_DUPLICATE MATCH_WEIGHT MG_EQUALITY ENTROPY_TEMP AUTHORITY'.split()
reasons='SOURCE_TWIN SOURCE_DIGEST SOURCE_BYTES SOURCE_MODEL SOURCE_LATTICE SOURCE_BOUNDARY SOURCE_SIZE SOURCE_COUPLING SOURCE_SCOPE LOWER_FACTOR ARCHIVE_ROLE ARCHIVE_DIGEST UPPER_PIN UPPER_PIN ACCEPT ACCEPT EDGE_CENSUS EDGE_CENSUS EDGE_CENSUS ACCEPT ACCEPT ACCEPT SPECTRAL ACCEPT ACCEPT ACCEPT ACCEPT TETRA_CENSUS TETRA_CENSUS TETRA_CENSUS MATCHING MATCHING STRICT_GATE ACCEPT AUTH_SCOPE'.split()
assert g['status']==pil['status']==target['status']=='PASS' and g['lane']==pil['lane']==target['lane']=='B' and g['claim_commit']==target['claim_commit']==CL and g['audit']==target['audit']==AUD and g['controls']==names
assert g['pilot_sha']==h(D/'GENERIC-PILOT.json') and g['pilot_bytes']==(D/'GENERIC-PILOT.json').stat().st_size and len(pil['records'])==2
for name,reason,x in zip(names,reasons,pil['control_evidence']):
 assert x['name']==name and x['expected']==x['actual']==reason and x['status']=='PASS'
 expected={'LEDGER_LINE':[('hash','UPPER_PIN'),('wrong-suffix','UPPER_PIN'),('bare','ACCEPT'),('weighted-decorated','ACCEPT'),('pyro-decorated','ACCEPT'),('pyro-outward','ACCEPT')],'STALE_UPPER':[('stale','UPPER_PIN'),('nonconservative-site','UPPER_PIN'),('nonconservative-raw','UPPER_PIN')],'AUTHORITY':[('scope','AUTH_SCOPE'),('clock','PHASE_CLOCK'),('projection','RESOURCE_CAP'),('writer-cap','RESOURCE_CAP')]}.get(name,[(name,reason)])
 assert [(y['name'],y['reason'])for y in x['subchecks']]==expected and all(y['status']==('ACCEPT'if y['reason']=='ACCEPT'else'REJECT')for y in x['subchecks'])
assert len(pil['control_evidence'])==35
p=g['pilots'];assert [x['index']for x in p]==[0,1]and all(all(type(x[k])is int and x[k]>0 for k in ('proof_ns','ingress_ns','writer_ns','bytes'))for x in p)
Q=2*(16*max(x['proof_ns']for x in p)+32*max(x['ingress_ns']for x in p)+16*max(x['writer_ns']for x in p))+5*10**9
assert g['qualification_ns']==Q and 0<g['elapsed_ns']<60*10**9-Q
assert g['projected_bytes']==sum((D/k).stat().st_size for k in set(pre)|{'AUTH.json','PRELOCK.sha256','GENERIC-PILOT.json'})+16*max(x['bytes']for x in p)+65536<14<<20
def check_graph(v):
 n=v['N'];p=v['proof'];lat=v['lattice'];j=None if v['J2'] is None else F(v['J2'])
 if lat=='chain':
  coords=[[i]for i in range(n)];nn=set();nnn=set()
  for i in range(n):
   for step,edges in [(1,nn)]+([(2,nnn)]if j is not None else []):
    k=i+step
    if v['boundary']=='P':k%=n
    if k<n:edges.add(tuple(sorted((i,k))))
  E=sorted(nn);E2=sorted(nnn);assert p['tetrahedra']==p['up_tetrahedra']==p['down_tetrahedra']==p['pair_lifts']==[]
  c=F(1)if j is None else 1-j if j<=F(1,4)else j+F(1,8)/j
 else:
  L=int(lat.rsplit('x',1)[1]);assert n==16*L and v['boundary']=='P' and j is None
  coords=[list(x)for x in itertools.product(range(2),range(2),range(L),range(4))]
  xyz=[tuple(2*x+o for x,o in zip(t[:3],((0,0,0),(1,0,0),(0,1,0),(0,0,1))[t[3]]))for t in coords]
  E=[];witness=[];period=[4,4,2*L]
  # Independently enumerate nearest translations in primitive integer coordinates
  # by physical Cartesian squared length, then reduce each unordered pair.
  near=[]
  for a,b,d in itertools.product((-1,0,1),repeat=3):
   cart=(a+d,a+b,b+d)
   if sum(x*x for x in cart)==2:near.append(((a,b,d),cart))
  assert len(near)==12
  for i,k in itertools.combinations(range(n),2):
   delta=tuple(a-b for a,b in zip(xyz[i],xyz[k]))
   hit=[(u,w)for u,w in near if all((x-y)%mod==0 for x,y,mod in zip(delta,u,period))]
   assert len(hit)<=1
   if hit:
    u,w=hit[0];E.append((i,k));witness.append([i,k,list(w),[(x-y)//mod for x,y,mod in zip(delta,u,period)]])
  assert p['pair_lifts']==witness;E2=[];c=F(1)
  es=set(E);tet=[]
  for i in range(n):
   nbr=[k for k in range(i+1,n)if(i,k)in es]
   for tri in itertools.combinations(nbr,3):
    if all(x in es for x in itertools.combinations(tri,2)):tet.append([i,*tri])
  assert p['tetrahedra']==tet and len(tet)==n//2
  assert Counter(tuple(e)for t in tet for e in itertools.combinations(t,2))==Counter(E) and Counter(i for t in tet for i in t)==Counter({i:2 for i in range(n)})
  up=[list(range(i,i+4))for i in range(0,n,4)];down=[t for t in tet if t not in up];assert p['up_tetrahedra']==up and p['down_tetrahedra']==down and sorted(sum(down,[]))==list(range(n))
 assert p['coords']==coords and p['nn']==[[i,k,'1']for i,k in E]and p['nnn']==[[i,k,str(j)]for i,k in E2]
 edges={e:F(1)for e in E}|{e:j for e in E2};w=max(edges.values());assert w==1 and c<=w and c>=w/2 and F(v['c'])==c and F(v['w'])==w
 m=p['matching'];assert sorted(sum(m,[]))==list(range(n))and all(edges[tuple(e)]==w for e in m)
 deg=Counter(i for e in edges for i in e);assert p['degree']==[deg[i]for i in range(n)]
 M={(i,i):c for i in range(n)}
 for (i,k),q in edges.items():M[i,k]=M[k,i]=q/2
 G=defaultdict(F)
 for q,row in p['gram_rows']:
  assert F(q)>=0 and len({i for i,x in row})==len(row) and all(0<=i<n for i,x in row)
  for i,x in row:
   for k,y in row:G[i,k]+=F(q)*F(x)*F(y)
 G={k:x for k,x in G.items()if x};assert G==M and p['gram_entries']==[[i,k,str(q)]for (i,k),q in sorted(G.items())]
 return len(E),len(E2)
lower={v['instance']:v for v in csv.DictReader(io.StringIO((D/'CURRENT-LOWER.csv').read_text()))};upper=(D/'CURRENT-UPPER.md').read_bytes().splitlines(keepends=True)
def archived(i,r):
 if i<5:
  rows=J(D/'JCHAIN-EXACT-REEVAL.json')['P100'];x=next(x for x in rows if x['j']==int(10*F(r['metadata']['params']['J2'])) and x['alt']is False)
  return tuple(F(*map(int,x[k]))for k in ('site','raw'))
 if i==5:
  z=(D/'PYRO48-AUDIT.md').read_text();m=re.search(r'Ordinary raw local minimum.*?full physical U(−\.[0-9]+)/site \(raw(−[0-9]+\.[0-9]+)',z);assert m
  return tuple(F(x.replace('−','-'))for x in m.groups())
 if i in (6,7):
  x=next(x for x in J(D/'PYRO64-96-ANALYTIC.json')['refinements']if x['N']==r['metadata']['n_sites']);z=x['best'];assert z in x['parts']and z['strict']is True and F(*map(int,z['site']))==min(F(*map(int,t['site']))for t in x['parts'])
  return tuple(F(*map(int,z[k]))for k in ('site','raw'))
 if i==8:
  lines=(D/'HEIS8-RESULT.md').read_text().splitlines()
  return tuple(F(next(l for l in lines if l.startswith('| '+name+' |')).split('|')[3].strip())for name in ('Physical S·S per site','QMBL Pauli total'))
 x=next(x for x in csv.DictReader(io.StringIO((D/'HEIS-CHAIN-BOUNDS.csv').read_text()))if x['instance']==r['id'])
 return F(x['site_upper']),F(x['raw_upper'])
def therm(v):
 n=v['N'];f=4*n;assert v['factor']==f and F(v['raw_lower'])==f*F(v['active_lower']);a,b=F(v['upper_physical']),F(v['upper_raw'])
 z=max(a,b/f);safe=F(math.ceil(z*10**12),10**12);L=F(-3,8);q=F(10,7)*(L-safe)
 assert F(v['safe_upper'])==safe and F(v['active_lower'])<=safe<L and F(v['class_floor'])==L and F(v['sufficient_T'])==q and 0<F(v['fixed_T'])<=q and v['strict']is True and v['status']=='PASS'
 return q
for i,x in enumerate(pil['records']):
 v=x['row'];raw=x['main'].encode();assert x['index']==i and raw==x['pin'].encode()==(D/f'SYNTH-{i}-main.json').read_bytes()==(D/f'SYNTH-{i}-pin.json').read_bytes() and len(raw)==x['source_bytes']==65536 and H(raw)==x['source_sha']==v['source_sha']and git(raw)==x['source_git']==v['source_git']
 s=rawjson(raw);assert (v['N'],v['model'],v['lattice'],v['boundary'])==(s['n_sites'],s['model'],s['lattice'],s['boundary']) and v['N']==[220,208][i]
 assert len(canon(v))==p[i]['bytes'] and v['proof']['archive_roles']==[] and v['proof']['archive_receipts']=={}
 check_graph(v);therm(v)
assert len(target['rows'])==target['qualified_count']==16
for i,r in enumerate(roster['rows']):
 z=D/f'ROW-{i}.json';v=J(z);b=(D/f'SOURCE-{i}-main.json').read_bytes();assert b==(D/f'SOURCE-{i}-pin.json').read_bytes() and H(b)==r['sha']==v['source_sha'] and git(b)==r['git']==v['source_git'] and len(b)==r['bytes']
 s=rawjson(b);assert {k:s[k]for k in r['metadata']}==r['metadata'] and tuple(v[k]for k in ('id','N','model','lattice','boundary'))==(r['id'],s['n_sites'],s['model'],s['lattice'],s['boundary'])
 assert v['J2']==(str(F(s['params']['J2']))if 'J2'in s['params']else None)
 l=lower[r['id']];assert l['proof_key']==r['lower_key'] and F(l['physical_lower_exact'])==F(v['active_lower'])==F(r['active_lower'])and F(l['storage_total_lower_exact'])==F(v['raw_lower'])==F(r['raw_lower']) and int(l['storage_per_physical_factor'])==v['factor']
 line=upper[r['registry_line']-1];assert H(line)==r['registry_line_sha']==v['proof']['registry_line_sha'];cells=line.decode().split('|');assert cells[1].strip()==r['id']
 def endpoint(text):
  s=text.strip().replace('−','-')
  if '≤'in s:
   lo,hi=s.split('≤');a=F(lo.strip());b=F(hi.strip().removesuffix(' S·S/site'));assert b>=a;return a
  for suffix in (' J/site (outward)',' Pauli total (outward)'):s=s.removesuffix(suffix)
  return F(s)
 u,w=map(endpoint,cells[2:4]);assert (u,w)==archived(i,r)==(F(v['upper_physical']),F(v['upper_raw']))==(F(r['registry_physical_upper_exact']),F(r['registry_raw_upper_exact']))
 assert v['proof']['archive_roles']==r['archive_roles'] and v['proof']['archive_receipts']=={k:archive[k]for k in r['archive_roles']}
 assert v['safe_upper']==r['selected_safe_site_upper'] and v['fixed_T']==r['fixed_threshold'] and v['sufficient_T']==r['sufficient_threshold_exact']
 e,e2=check_graph(v);q=therm(v)
 assert z.read_bytes()==canon(v) and z.stat().st_size<=max(x['bytes']for x in p)
 assert target['rows'][i]==dict(id=v['id'],row_sha=h(z),bytes=z.stat().st_size,status='PASS',fixed_T=v['fixed_T'])
 print(i,v['id'],e,e2,v['fixed_T'],str(q))
assert 1+F(7,10)+F(7,10)**2/2+F(7,10)**3/6>2
final={q.name:h(q)for q in D.iterdir()};print('PASS B-only',len(final),H(''.join(final[k]+'  '+k+'\n'for k in sorted(final)).encode()),h(R/'NATIVE.json'),Q,len(monitor),len(pil['control_evidence']))
