import json,hashlib,tarfile,io,csv,pathlib,collections
from fractions import Fraction as F
from decimal import Decimal
base='/tmp/Shastry64-J08-rectangle-polynomial-LaneB'
s=pathlib.Path(base+'-actual-20270102'); n=pathlib.Path(base+'-native-20270102')
def raw(k):return (s/k).read_bytes()
def j(k):return json.loads(raw(k))
def C(x):return (json.dumps(x,sort_keys=True,separators=(',',':'))+'\n').encode()
def H(x):return hashlib.sha256(x).hexdigest()
def G(x):return hashlib.sha1(b'blob '+str(len(x)).encode()+b'\0'+x).hexdigest()
def manifest(b):
 d={}
 for line in b.decode().splitlines():
  h,k=line.split('  ');assert k not in d;d[k]=h
 return d
m=manifest(raw('PRELOCK.sha256')); assert len(m)==31 and set(x.name for x in s.iterdir())==set(m)|{'AUTH.json','PRELOCK.sha256','GENERIC.json','GENERIC-PILOT.json','TARGET.json'};assert all(H(raw(k))==h for k,h in m.items())
a=j('AUTH.json'); o=j('OWNERSHIP.json');g=j('GENERIC.json');p=j('GENERIC-PILOT.json');t=j('TARGET.json')
assert H(raw('PRELOCK.sha256'))==a['prelock_sha'] and H(raw('checker.py'))==a['checker_sha'] and H(raw('SOURCE-REVIEW.md'))==a['source_review_sha']=='8c05e94b0836f953e33ebde15a38ad88adf767cd90ba99219495c7e62bdb7a61'
assert H(raw('OWNERSHIP.json'))==a['ownership_sha'] and H(raw('POSTCLAIM-AUDIT.json'))==a['audit'] and G(raw('CLAIM.md'))==a['claim_git']
assert all(a[k]==o[k] for k in ['audit','claim_commit','claim_git','common_manifest_sha','cpu','lane','source_review_sha']) and a['status']=='AUTHORIZED-ONCE' and a['lane']=='B'
cm=pathlib.Path('/tmp/Shastry64-J08-rectangle-polynomial-common-source-20270102'); assert len(list(cm.iterdir()))==28 and all(raw(x.name)==x.read_bytes() for x in cm.iterdir())
pr=p['provenance'];z=raw('DONOR-independent-audit.tar.gz');assert H(z)==pr['archive_sha']
with tarfile.open(fileobj=io.BytesIO(z),mode='r:gz') as tf:
 d={x.name:tf.extractfile(x).read() for x in tf.getmembers() if x.isfile()}
 assert len(d)==9 and H(d['SHA256SUMS'])==pr['manifest_sha']
 assert manifest(d['SHA256SUMS'])==pr['members'] and all(H(d[k])==h for k,h in pr['members'].items())
assert all(H(raw(k))==h for k,h in pr['source_pins'].items())
def audit(r,ro,b,c,synthetic):
 assert b==c and H(b)==r['source_sha']==ro['source_sha'] and G(b)==r['source_git']==ro['source_git'] and len(b)==ro['source_bytes']
 x=json.loads(b,parse_float=Decimal);L=ro['L'];N=L*L;J=F(ro['J']);assert x['model']=='ShastrySutherland' and x['lattice']=='square' and x['boundary']=='P' and x['n_sites']==N==r['Nsites'] and x['instance_id']==r['id']==ro['id'] and F(x['params']['J'])==J==F(r['J']) and F(x['params']['Jd'])==1 and x['cluster']==ro['cluster']
 def site(x,y):return (x%L)*L+y%L
 def edge(u,v):return tuple(sorted((u,v)))
 nn=set();dd=set();adj=collections.defaultdict(set)
 for x in range(L):
  for y in range(L):
   u=site(x,y)
   for v in [site(x+1,y),site(x,y+1)]:nn.add(edge(u,v))
   if y%2==0:dd.add(edge(u,site(x+1,y+(1 if x%2==0 else -1))))
 nn=sorted(nn);dd=sorted(dd);assert len(nn)==2*N and len(dd)==N//2 and r['nn']==list(map(list,nn)) and r['diag']==list(map(list,dd));assert r['coords']==[[x,y] for x in range(L) for y in range(L)]
 for u,v in nn:adj[u].add(v);adj[v].add(u)
 tri=sorted([u,v,w] for u,v in dd for w in adj[u]&adj[v]);assert tri==r['triangles'] and len(tri)==N and collections.Counter(tuple(x[:2]) for x in tri)==dict.fromkeys(dd,2) and sorted(x[2] for x in tri)==list(range(N));assert sorted(edge(i,w) for u,v,w in tri for i in [u,v])==nn
 blocks=[[site(a+i,b+j) for j in range(2) for i in range(4)] for a in range(0,L,4) for b in range(1,L,2)];assert blocks==r['blocks'] and sorted(sum(blocks,[]))==list(range(N));which={u:i for i,e in enumerate(blocks) for u in e};ec=[[u,v,k,which[u],which[v]] for k,es in [('NN',nn),('DIAG',dd)] for u,v in es];assert ec==r['edge_classes']
 assert sum(x[3]==x[4] for x in ec)==11*N//8 and sum(x[3]!=x[4] for x in ec)==9*N//8
 scale=4*J.denominator;le=None
 for bl in blocks:
  e=sorted([*edge(bl.index(u),bl.index(v)),w] for es,w in [(nn,J.numerator),(dd,J.denominator)] for u,v in es if u in bl and v in bl)
  if le is None:le=e
  assert e==le==r['local_edges']
 assert r['scale']==scale and r['shift']==32 and r['power']==6
 # independent explicit plaquette Cartesian product and gather spin-swap rows.
 seed=[]
 def amp(m,sites):
  k=sum(((m>>u)&1)<<i for i,u in enumerate(sites))
  return {5:2,10:2,3:-1,6:-1,9:-1,12:-1}.get(k,0)
 for m0 in range(256):seed.append(amp(m0,[0,1,5,4])*amp(m0,[2,3,7,6]))
 assert sum(v*v for v in seed)==144 and list(map(int,r['seed']))==seed
 def K(v):
  y=[]
  for m0 in range(256):
   word=list(map(int,format(m0,'08b')[::-1]))
   total=0
   for i,k,w in le:
    b=word.copy();b[i],b[k]=b[k],b[i];dst=sum(bit<<i for i,bit in enumerate(b));total+=w*(2*v[dst]-v[m0])
   y.append(total)
  return y
 v=seed
 for i,record in enumerate(r['vectors']):
  if i:v=[32*x-y for x,y in zip(v,K(v))]
  assert v==list(map(int,record)) and all(v[m0]==v[255-m0] and (not v[m0] or m0.bit_count()==4) for m0 in range(256))
 assert len(r['vectors'])==7
 kv=K(v);assert kv==list(map(int,r['Kv']));norm=sum(x*x for x in v);q=sum(x*y for x,y in zip(v,kv));assert norm>0 and norm==int(r['norm']) and q==int(r['Q'])
 assert H(C([str(x*x) for x in v]))==r['proof']['norm_terms_sha'] and H(C([str(x*y) for x,y in zip(v,kv)]))==r['proof']['rayleigh_terms_sha']
 mm=[[sum(v[m0]*v[m0^(1<<i)] for m0 in range(256)),0,sum((2*((m0>>i)&1)-1)*v[m0]**2 for m0 in range(256))] for i in range(8)]
 assert mm==[[0,0,0]]*8 and r['proof']['means_numerators']==[['0']*3]*8 and r['proof']['provenance']==pr
 u=F(q,8*scale*norm);bnd=F(-((-u.numerator*10**9)//u.denominator),10**9)
 assert u==F(r['upper_exact']) and bnd==F(r['upper_physical']) and r['factor']==ro['factor']==4*N and F(r['upper_total'])==4*N*bnd and F(r['active_lower'])==F(ro['physical_lower'])<=bnd and F(r['raw_lower'])==F(ro['raw_lower'])==4*N*F(r['active_lower'])
 if synthetic:assert r['class_floor'] is None and not r['class_exclusion'] and r['triplet_lower'] is None
 else:
  assert r['class_floor']=='-41/100' and r['class_exclusion'] is (bnd<F(-41,100)) and F(r['triplet_lower'])==max(F(0),(F(-3,8)-bnd)/F(3,10)) and bnd<F(ro['physical_old_upper'])
 assert r['status']=='PASS'
 print('ROW',r['id'],'edges',len(nn),len(dd),'triangles',len(tri),'blocks',len(blocks),'norm',norm,'Q',q,'upper',bnd,'class',r['class_exclusion'],'triplet',r['triplet_lower'])
assert p['status']==g['status']==t['status']=='PASS' and H(raw('GENERIC-PILOT.json'))==g['pilot_sha'] and len(raw('GENERIC-PILOT.json'))==g['pilot_bytes']
ctrl=j('CONTROLS.json');ev=p['control_evidence'];assert len(ctrl)==len(ev)==35
for i,(spec,e) in enumerate(zip(ctrl,ev)):
 assert spec['index']==i and e['name']==spec['name']==g['controls'][i] and e['expected']==e['actual']==spec['expected'] and e['status']=='PASS'
 assert (len(set(x['name'] for x in e['subchecks']))==len(e['subchecks'])>0 or (e['name']=='SOURCE_COUPLING' and [x['name'] for x in e['subchecks']]==['J','J','Jd','J'])) and any(x['reason']==spec['expected'] for x in e['subchecks']) and all(x['status']==('ACCEPT' if x['reason']=='ACCEPT' else 'REJECT') and x['reason'] in ('ACCEPT',spec['expected']) for x in e['subchecks'])
print('CONTROLS',len(ev),sum(len(e['subchecks']) for e in ev))
for i,x in enumerate(p['records']):
 b=raw(f'FIXTURE-{i}-main.json');c=raw(f'FIXTURE-{i}-pin.json');assert x['index']==i and x['main'].encode()==b and x['pin'].encode()==c
 assert j('FIXTURE-MANIFEST.json')[f'FIXTURE-{i}-main.json']=={'bytes':len(b),'sha256':H(b),'git':G(b)}
 assert x['roster']['L']==[12,16][i] and F(x['roster']['J'])==[F(3,4),F(7,8)][i]
 audit(x['row'],x['roster'],b,c,True);assert len(C(x['row']))==g['pilots'][i]['bytes']
ro=j('ROSTER.json');audit(t['row'],ro,raw('SOURCE-main.json'),raw('SOURCE-pin.json'),False)
lo=[x for x in csv.DictReader(io.StringIO(raw('CURRENT-LOWER.csv').decode())) if x['instance']==ro['id']];assert len(lo)==1 and F(lo[0]['physical_lower_exact'])==F(ro['physical_lower']) and F(lo[0]['storage_total_lower_exact'])==F(ro['raw_lower']) and int(lo[0]['storage_per_physical_factor'])==ro['factor'];print('LOWER',lo[0])
up=[line for line in raw('CURRENT-UPPER.md').decode().splitlines() if line.startswith('| '+ro['id']+' |')];assert len(up)==1 and up[0].split('|')[2:4]==[' -2/5 ',' -512/5 '];print('UPPER',up[0])
assert H(C(t['row']))==t['row_sha'] and len(C(t['row']))==t['row_bytes']<=max(x['bytes'] for x in g['pilots']) and H(raw('GENERIC.json'))==t['generic_sha']
q=2*(max(x['proof_ns'] for x in g['pilots'])+2*max(x['ingress_ns'] for x in g['pilots'])+max(x['writer_ns'] for x in g['pilots']))+5*10**9
assert q==g['qualification_ns'] and q+g['elapsed_ns']<60*10**9 and g['projected_bytes']<14*2**20
nr=json.loads((n/'NATIVE.json').read_bytes()); cfg=pathlib.Path(base+'-native-config.json').read_bytes();cf=json.loads(cfg);assert H(cfg)==nr['config_sha'] and cf['command']==nr['command'] and cf['cpu']==nr['cpu']==a['cpu']==4 and cf['duration']==60
assert nr['native_exit']==0 and nr['guard_stop'] is None and nr['status']=='PASS' and nr['remaining_processes']==[] and nr['auth_sha']==H(raw('AUTH.json')) and nr['prelock_sha']==a['prelock_sha']
for k in ('','_mono'):
 assert nr['original_start'+k+'_ns']==a['start'+k+'_ns'] and nr['original_hard'+k+'_ns']==a['hard'+k+'_ns'] and a['hard'+k+'_ns']-a['start'+k+'_ns']==60*10**9
assert a['start_ns']<=nr['launch_epoch_ns']<nr['finish_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=nr['launch_mono_ns']<nr['finish_mono_ns']<a['hard_mono_ns'] and nr['native_cpu_s']<60
mb=(n/'monitor.jsonl').read_bytes();ms=[json.loads(x) for x in mb.splitlines()];assert H(mb)==nr['monitor_sha'] and len(ms)==nr['samples']>0
for key,nkey,cap in [('as_bytes','peak_observed_AS_bytes',128*2**20),('rss_bytes','peak_observed_RSS_bytes',128*2**20),('owned_bytes','peak_owned_bytes',16*2**20)]:assert max(x[key] for x in ms)<=nr[nkey]<cap and (key=='owned_bytes' or max(x[key] for x in ms)==nr[nkey])
assert nr['aggregate_hwm_bound_bytes']<128*2**20 and all(H((n/f'native.{k}').read_bytes())==nr[k+'_sha'] for k in ('stdout','stderr'))
print('CUSTODY',H((n/'NATIVE.json').read_bytes()),'Q',q,'samples',len(ms),'final roles',len(list(s.iterdir())),'final stage',sum(x.stat().st_size for x in s.iterdir()))
print('PASS')
