# Independent read-only WeightedAF16 A actual raw audit; invoke only after root reports actual native and external exit0.
import json,hashlib,csv,sys,io,re,os,stat
from pathlib import Path
from decimal import Decimal
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
T=Path('/tmp');P=T/'WeightedAF16-LaneA-actual-20270102';R=T/'WeightedAF16-LaneA-native-20270102';X=T/'WeightedAF16-source-activation-20270102';CF=T/'WeightedAF16-LaneA-native-config.json'
AS=128<<20;SCR=16<<20;EVID=14<<20;NS=10**9;CLAIM='9a5ca7882bb716b9aeadc4655f7ac230b086c5be';CG='92e9982bc16782b5131ade18b4c500898dbbdaa4';AUD='7a1fe1effaca45a87dda92e8bac4328fcf452caafcb067911cbf5e854e21e6d4';MAN='a9f6843e1a75ada256d0c554625d7b90aea3ac6b5e98ad0da9297a56e59603c6'
SCOPE='WeightedAF16-finite-Schmidt-covariance-Gibbs-depth';A='66dea7d2d19b9352ba920b92a2df80a4bbf3736e96acf6eb2b4c07485b31d952';AUTHORIZER='4b2c0e3eb2b911491f0638f8298f7839e12884cdccfae898a9961b769238080d';MON='675526df5db8e47108e179898b924e5b0246ddbac1592aa98e64a42d9f2a3e0d';PY='/opt/codex/runtimes/codex-primary-runtime/dependencies/python/bin/python3.12';PYSHA='ffa91f4fb142089dcfe1b2b874ce8641ef1a6f55c2505b8a81ca687ed7b8e796'
h=lambda b:hashlib.sha256(b).hexdigest();git=lambda b:hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
C=lambda x:(json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=True)+'\n').encode()
def read(p):
 s=p.lstat();assert stat.S_ISREG(s.st_mode)and s.st_nlink==1 and s.st_uid==os.getuid();b=p.read_bytes();t=p.lstat();assert (s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns)==(t.st_dev,t.st_ino,t.st_size,t.st_mtime_ns) and len(b)==s.st_size;return b
H=lambda p:h(read(p))
def uniq(z):
 x={}
 for k,v in z:assert k not in x;x[k]=v
 return x
def J(p,decimal=False):
 return json.loads(read(p),object_pairs_hook=uniq,**({'parse_float':Decimal}if decimal else {}))
def mf(p):
 b=read(p);d={}
 for line in b.decode().splitlines():
  v,k=line.split('  ');assert k not in d;d[k]=v
 assert b==''.join(d[k]+'  '+k+'\n'for k in sorted(d)).encode();return d
def transport():
 n=J(R/'NATIVE.json');c=J(CF);a=J(P/'AUTH.json');o=J(P/'OWNERSHIP.json');p=mf(P/'PRELOCK.sha256');cm=mf(T/'WeightedAF16-common-source-20270102-manifest.sha256')
 assert len(sys.argv)==2 and H(R/'NATIVE.json')==sys.argv[1] and H(T/'WeightedAF16-common-source-20270102-manifest.sha256')==MAN
 assert len(cm)==60 and all(p[k]==v for k,v in cm.items()) and len(p)==63 and all(H(P/k)==v for k,v in p.items())
 out={'GENERIC.json','GENERIC-PILOT.json','TARGET.json'}|{f'ROW-{i}.json'for i in range(16)}
 assert {f.name for f in P.iterdir()}==set(p)|{'AUTH.json','PRELOCK.sha256'}|out and len(list(P.iterdir()))==84
 assert {f.name for f in R.iterdir()}=={'native.stdout','native.stderr','monitor.jsonl','NATIVE.json'}
 assert o==dict(claim_commit=CLAIM,claim_git=CG,audit=AUD,common_manifest_sha=MAN,lane='A',cpu=3,scope=SCOPE,stage=P.name,source_review_sha=p['SOURCE-REVIEW.md'])
 assert a['status']=='AUTHORIZED-ONCE'and a['claim_commit']==CLAIM and a['claim_git']==CG and a['audit']==AUD and a['common_manifest_sha']==MAN and a['lane']=='A'and a['cpu']==3 and a['checker_sha']==p['checker.py']==A and a['ownership_sha']==p['OWNERSHIP.json'] and a['source_review_sha']==p['SOURCE-REVIEW.md']
 assert set(a)=={'status','claim_commit','claim_git','audit','common_manifest_sha','prelock_sha','checker_sha','source_review_sha','ownership_sha','lane','cpu','start_ns','hard_ns','start_mono_ns','hard_mono_ns'} and all(a[k]==c[k]==n['original_'+k]for k in ('start_ns','hard_ns','start_mono_ns','hard_mono_ns'))
 assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==60*NS and a['start_ns']<=n['launch_epoch_ns']<=n['finish_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=n['launch_mono_ns']<=n['finish_mono_ns']<a['hard_mono_ns']
 assert c['stage']==str(P)and c['parent']==str(R)and c['lane']=='A'and c['claim_commit']==CLAIM and c['claim_git']==CG and c['audit']==AUD and c['common_manifest_sha']==MAN and c['cpu']==3 and c['as']==c['rss']==AS and c['fsize']==c['scratch']==SCR and c['evidence']==EVID and c['duration']==60
 assert n['prelock_sha']==c['prelock_sha']==a['prelock_sha']==H(P/'PRELOCK.sha256') and n['auth_sha']==c['auth_sha']==H(P/'AUTH.json') and n['config_sha']==H(CF)
 assert c['release_sha']==n['release_sha']==H(X/'RELEASE-A.json');r=J(X/'RELEASE-A.json');assert r['source_review']=='1351ab2d5ec4ec51c36ee683f8c47d72e4efc2d18d8a4a91048dfd9ee0b6c841' and r['activation_review']=='87c22cf74377015fc641800f03230880bcde267f783b768889ab474a1a94c8f4' and r['authorizer_review']==r['monitor_review']=='b6d7ffa469beb48490807335c560b302682e59a81e1dc37ac9a5cef3725072c7' and r['authorizer_activation_review']==r['monitor_activation_review']=='ee2e648598bad0439a56dd44efbcebb5bd28594b317cc752e204e39005fdd968' and r['active']==A and r['authorizer_sha']==AUTHORIZER==H(T/'WeightedAF16-authorize-once-active-v1.py') and r['monitor_sha']==MON==H(T/'WeightedAF16-direct-native-monitor-active-v1.py') and r['source_review']==p['SOURCE-REVIEW.md'] and all(H(Path(k))==v for k,v in c['support_hashes'].items())
 assert n['command']==c['command']==[PY,'-I','-B','checker.py','--auth','AUTH.json','--auth-sha',n['auth_sha'],'--prelock','PRELOCK.sha256','--prelock-sha',n['prelock_sha'],'--root-sentinel','ROOT-AUTHORIZED-ONCE']
 assert n['python_sha']==c['python_sha']==PYSHA==h(Path(PY).read_bytes()) and n['exec_identity']==[Path(PY).stat().st_dev,Path(PY).stat().st_ino]
 assert n['status']=='PASS' and type(n['native_exit'])is int and n['native_exit']==0 and n['guard_stop'] is None and n['remaining_processes']==n['residue_observed']==[] and n['cleanup_passes']>0 and n['cleanup_kills']==0
 assert 0<n['native_cpu_s']<=60 and 0<n['wait4_hwm_bytes']+n['parent_hwm_bytes']<=n['aggregate_hwm_bound_bytes']<AS and 0<n['peak_observed_AS_bytes']<=AS and 0<n['peak_observed_RSS_bytes']<AS and 0<n['peak_owned_bytes']<EVID
 assert n['stdout_sha']==H(R/'native.stdout') and n['stderr_sha']==H(R/'native.stderr') and read(R/'native.stderr')==b'' and n['monitor_sha']==H(R/'monitor.jsonl')
 m=[json.loads(l,object_pairs_hook=uniq)for l in read(R/'monitor.jsonl').splitlines()];assert len(m)==n['samples']==n['limit_samples']>0
 limits={'limits':[[AS,AS],[60,60],[SCR,SCR],[0,0]],'affinity':[3]};assert n['parent_limits']==limits
 for v in m:
  assert len(v['tree'])==2 and len({z[0]for z in v['tree']})==2 and all(z[2]>0 and z[3]>0 for z in v['tree'])and any(z[:2]==[n['pid'],n['direct_birth']]for z in v['tree'])
  assert v['exec_identity']==n['exec_identity'] and v['direct_birth']==n['direct_birth'] and v['limits_by_pid']=={str(z[0]):limits for z in v['tree']}
  assert v['as_bytes']==sum(z[2]for z in v['tree']) and v['rss_bytes']==sum(z[3]for z in v['tree']) and 0<v['as_bytes']<=AS and 0<v['rss_bytes']<AS and 0<v['owned_bytes']<EVID
  assert n['launch_epoch_ns']<=v['epoch_ns']<=n['finish_epoch_ns'] and n['launch_mono_ns']<=v['mono_ns']<=n['finish_mono_ns']
 assert max(v['as_bytes']for v in m)<=n['peak_observed_AS_bytes'] and max(v['rss_bytes']for v in m)<=n['peak_observed_RSS_bytes'] and max(v['owned_bytes']for v in m)<=n['peak_owned_bytes']
 print('native transport PASS',len(m),n['native_cpu_s'],n['aggregate_hwm_bound_bytes'],n['peak_owned_bytes'])
 return a,p
def graph(v):
 n=v['N'];q=v['proof'];lat=v['lattice'];j=F(v['J2'])if v['J2']is not None else None;PBC=v['boundary']=='P'
 if lat=='chain':
  coords=[[i]for i in range(n)]
  def dist(i,j):
   d=j-i
   return min(d,n-d)if PBC else d
  nn=[[i,k,'1']for i,k in combinations(range(n),2)if dist(i,k)==1];nnn=[[i,k,str(j)]for i,k in combinations(range(n),2)if j is not None and dist(i,k)==2]
  assert q['tetrahedra']==q['up']==q['down']==[]
  c=1 if j is None else max(j+1/(8*j) if j>=F(1,4) else 1-j,1-j)
 else:
  z=int(lat.split('x')[-1]);dims=(2,2,z);assert n==16*z and PBC and j is None
  coords=[list(x)for x in product(range(2),range(2),range(z),range(4))]
  b0=((0,0,0),(1,0,0),(0,1,0),(0,0,1));pts=[tuple(2*x+b0[t][k]for k,x in enumerate((a,b,d)))for a,b,d,t in coords]
  # All-pair quotient via independent primitive metric contact vectors (no tetra generation).
  contact={(0,0,1),(0,1,0),(1,0,0),(0,1,-1),(1,0,-1),(1,-1,0)}
  contact|={tuple(-v for v in x)for x in list(contact)}
  nn=[]
  for i,k in combinations(range(n),2):
   delta=tuple(pts[k][h]-pts[i][h]for h in range(3))
   if any(all((delta[h]-u[h])%(2*dims[h])==0 for h in range(3))for u in contact):nn.append([i,k,'1'])
  nnn=[];c=1
  E={tuple(e[:2])for e in nn};adj={i:{b if a==i else a for a,b in E if a==i or b==i}for i in range(n)}
  assert all(len(a)==6 for a in adj.values())
  # Independently recover two tetrahedra from all-pair graph cliques.
  tet=set()
  for i in range(n):
   for a in combinations(sorted(adj[i]),3):
    if all(y in adj[x]for x,y in combinations(a,2)):tet.add(tuple(sorted((i,*a))))
  assert sorted(map(list,tet))==q['tetrahedra'] and len(tet)==n//2
  for x in (q['up'],q['down']):assert Counter(i for z in x for i in z)==Counter({i:1 for i in range(n)})
  assert sorted(q['up']+q['down'])==q['tetrahedra'] and Counter(tuple(sorted((a,b)))for t in tet for a,b in combinations(t,2))==Counter(E)
 assert q['coords']==coords and q['nn']==nn and q['nnn']==nnn and F(v['c'])==F(c) and F(v['w'])==1 and F(c)<=1
 E={tuple(e[:2]):F(e[2])for e in nn+nnn};assert len(E)==len(nn)+len(nnn)
 m=q['matching'];assert Counter(i for t in m for i in t)==Counter({i:1 for i in range(n)}) and all(E[tuple(t)]==1 for t in m)
 d=Counter(i for e in E for i in e);assert q['degree']==[[k,d[k]]for k in range(n)] and F(v['class_floor'])==F(-3,8)
 assert F(q['entropy_cubic'])==sum((F(7,10)**k/F([1,1,2,6][k])for k in range(4)),F(0))>2
 assert F(v['sufficient_T'])==F(10,7)*(F(v['class_floor'])-F(v['safe_upper'])) and 0<F(v['fixed_T'])<=F(v['sufficient_T']) and v['strict'] is True and v['status']=='PASS'
 print(v['id'],'graph',n,len(nn),len(nnn),'PASS')
def source(raw,pin,v,meta,sy=False):
 assert raw==pin and h(raw)==v['source_sha'] and git(raw)==v['source_git']
 o=json.loads(raw,parse_float=Decimal,object_pairs_hook=uniq)
 assert o['instance_id']==v['id'] and o['model']==v['model'] and o['n_sites']==v['N'] and o['lattice']==v['lattice'] and o['boundary']==v['boundary']
 assert (F(o['params']['J2'])==F(v['J2'])if v['model']=='J1J2'else o['params']=={} and v['J2']is None)
 if not sy:assert all(o[k]==x for k,x in meta.items())
 assert v['factor']==4*v['N'] and F(v['raw_lower'])==F(v['active_lower'])*v['factor']
def controls(g,b):
 names='SOURCE_TWIN SOURCE_DIGEST SOURCE_BYTES MODEL LATTICE BOUNDARY SIZE COUPLING SYNTHETIC_SCOPE FACTOR ARCHIVE_ROLE ARCHIVE_DIGEST LEDGER_LINE STALE_UPPER OPEN_CHAIN PERIODIC_CHAIN EDGE_DUPLICATE EDGE_OMISSION EDGE_WEIGHT FOURIER_LOW FOURIER_EQUAL FOURIER_HIGH SPECTRAL_FALSE CLASS_INTERIOR CLASS_CONTINUITY SCHMIDT_COVARIANCE NONBONDED_MIXTURE TETRA_DUPLICATE TETRA_OMISSION TETRA_WRAP MATCH_DUPLICATE MATCH_WEIGHT MG_EQUALITY ENTROPY_TEMP AUTHORITY'.split()
 expected='SOURCE_TWIN SOURCE_DIGEST SOURCE_BYTES SOURCE_MODEL SOURCE_LATTICE SOURCE_BOUNDARY SOURCE_SIZE SOURCE_COUPLING SOURCE_SCOPE LOWER_FACTOR ARCHIVE_ROLE ARCHIVE_DIGEST UPPER_PIN UPPER_PIN ACCEPT ACCEPT EDGE_CENSUS EDGE_CENSUS EDGE_CENSUS ACCEPT ACCEPT ACCEPT SPECTRAL ACCEPT ACCEPT ACCEPT ACCEPT TETRA_CENSUS TETRA_CENSUS TETRA_CENSUS MATCHING MATCHING STRICT_GATE ACCEPT AUTH_SCOPE'.split()
 assert g['controls']==names and [z['name']for z in b['control_evidence']]==names and len(expected)==35
 for z,k,w in zip(b['control_evidence'],names,expected):
  assert z['expected']==z['actual']==w and z['status']=='PASS'
  sub=z['subchecks']
  if k=='LEDGER_LINE':want=[('line-sha','UPPER_PIN'),('bare-rational','ACCEPT'),('J1J2-outward','ACCEPT'),('pyro-decorated','ACCEPT'),('pyro48-unicode','ACCEPT')]
  elif k=='STALE_UPPER':want=[(x,'UPPER_PIN')for x in ('stale-primary','wrong-suffix','nonconservative-display','wrong-outward-unit')]
  elif k=='AUTHORITY':want=[('authority-'+x,'AUTH_SCOPE')for x in ('claim_commit','lane','status','prelock_sha')]+[('original-clock','PHASE_CLOCK'),('projection-cap','RESOURCE_CAP'),('writer-roundtrip','ACCEPT')]
  else:want=[(k,w)]
  assert sub==[{'name':x,'reason':v,'status':'PASS'}for x,v in want]
 print('35 exact generic controls',sum(len(z['subchecks'])for z in b['control_evidence']),'subchecks PASS')
a,p=transport();g=J(P/'GENERIC.json');b=J(P/'GENERIC-PILOT.json');assert g['status']==b['status']=='PASS'and g['lane']==b['lane']=='A'and g['pilot_sha']==H(P/'GENERIC-PILOT.json')and g['pilot_bytes']==(P/'GENERIC-PILOT.json').stat().st_size
controls(g,b);pilot=g['pilots'];assert len(pilot)==len(b['records'])==2 and [x['index']for x in pilot]==[0,1]
B=max(x['bytes']for x in pilot);Q=2*(16*max(x['proof_ns']for x in pilot)+32*max(x['ingress_ns']for x in pilot)+16*max(x['writer_ns']for x in pilot))+5*NS
assert g['qualification_ns']==Q and g['elapsed_ns']+Q<60*NS and all(all(type(x[k])is int and x[k]>0 for k in ('proof_ns','ingress_ns','writer_ns','bytes'))for x in pilot)
assert g['projected_bytes']==sum((P/k).stat().st_size for k in set(p)|{'AUTH.json','PRELOCK.sha256','GENERIC.json','GENERIC-PILOT.json'})+16*B+65536<EVID
for i,x in enumerate(b['records']):
 v=x['row'];raw=x['main'].encode('ascii');assert raw==x['pin'].encode('ascii')==read(P/f'SYNTH-{i}-main.json')==read(P/f'SYNTH-{i}-pin.json') and len(raw)==x['source_bytes']==65536 and h(raw)==x['source_sha']==v['source_sha'] and git(raw)==x['source_git']==v['source_git'] and len(C(v))==pilot[i]['bytes']
 assert v['N']==(220,208)[i]and v['upper_physical']==v['safe_upper']=='-2/5' and F(v['upper_raw'])==F(-2,5)*v['factor'] and v['fixed_T']=='1/100'
 source(raw,raw,v,{},True);graph(v)
r=J(P/'ROSTER.json',True);arch={}
for x in r['archive']:
 raw=read(P/x['role']);assert len(raw)==x['bytes'] and h(raw)==x['sha'] and git(raw)==x['git'];arch[x['role']]=raw
assert len(arch)==12
up=read(P/'CURRENT-UPPER.md').splitlines(True);low={x['instance']:x for x in csv.DictReader(io.StringIO(read(P/'CURRENT-LOWER.csv').decode()))}
jc=json.loads(arch['JCHAIN-EXACT-REEVAL.json']);py=json.loads(arch['PYRO64-96-ANALYTIC.json']);hs={x['instance']:x for x in csv.DictReader(io.StringIO(arch['HEIS-CHAIN-BOUNDS.csv'].decode()))}
arr=lambda v:F(int(v[0]),int(v[1]))
t=J(P/'TARGET.json');assert t['status']=='PASS' and len(t['rows'])==t['qualified_count']==len(r['rows'])==16 and t['lane']=='A'
for i,x in enumerate(r['rows']):
 f=P/f'ROW-{i}.json';v=J(f);assert t['rows'][i]==dict(id=x['id'],row_sha=H(f),bytes=f.stat().st_size,status='PASS',fixed_T=v['fixed_T']) and f.stat().st_size<=B
 raw=read(P/f'SOURCE-{i}-main.json');pin=read(P/f'SOURCE-{i}-pin.json');assert len(raw)==x['bytes'] and h(raw)==x['sha']==v['source_sha'] and git(raw)==x['git']==v['source_git'];source(raw,pin,v,x['metadata'])
 l=low[x['id']];assert F(l['physical_lower_exact'])==F(x['active_lower'])==F(v['active_lower']) and F(l['storage_total_lower_exact'])==F(x['raw_lower'])==F(v['raw_lower']) and F(l['storage_per_physical_factor'])==x['factor']==v['factor']
 line=up[x['registry_line']-1];assert x['registry_line_sha']==v['proof']['registry_line_sha'] and x['registry_line_sha']in (h(line),h(line.rstrip(b'\n'))) and v['proof']['archive_roles']==x['archive_roles']
 fields=line.decode().split('|');assert fields[1].strip()==v['id'];us,vs=[z.strip()for z in fields[2:4]]
 if ' ≤ 'in us:
  a0,a1=us.split(' ≤ ');b0,b1=vs.split(' ≤ ');a1=a1.removesuffix(' S·S/site');u,w=F(a0),F(b0);assert 0<=F(a1)-u<F(1,10**12) and 0<=F(b1)-w<F(1,10**12)
 elif 'outward'in us:u,w=F(us.split()[0].replace('−','-')),F(vs.split()[0].replace('−','-'))
 else:u,w=F(us),F(vs)
 assert u==F(x['registry_physical_upper_exact'])==F(v['upper_physical']) and w==F(x['registry_raw_upper_exact'])==F(v['upper_raw'])
 if x['family']=='J1J2-P100':
  y=next(y for y in jc['P100']if F(y['j'],10)==F(v['J2']));assert arr(y['site'])==u and arr(y['raw'])==w
 elif x['family']=='finite-short-pyrochlore':
  if v['N']==48:assert 'full physical U−.491927488521/site (raw−94.450077796149)'in arch['PYRO48-AUDIT.md'].decode() and u==F('-.491927488521')and w==F('-94.450077796149')
  else:
   y=next(y for y in py['refinements']if y['N']==v['N']);z=min(y['parts'],key=lambda z:arr(z['site']));assert z==y['best'] and arr(z['site'])==u and arr(z['raw'])==w
 elif v['id']=='Heisenberg/chain_8_P':assert str(u) in arch['HEIS8-RESULT.md'].decode() and str(w)in arch['HEIS8-RESULT.md'].decode()
 else:assert F(hs[v['id']]['site_upper'])==u and F(hs[v['id']]['raw_upper'])==w
 q=max(u,w/v['factor'])*10**12;safe=F(-((-q.numerator)//q.denominator),10**12)
 assert safe==F(x['selected_safe_site_upper'])==F(v['safe_upper']) and F(v['sufficient_T'])==F(x['sufficient_threshold_exact']) and F(v['fixed_T'])==F(x['fixed_threshold'])
 graph(v)
print('FULL WEIGHTEDAF16 A ACTUAL INDEPENDENT PASS',H(P/'TARGET.json'),H(R/'NATIVE.json'),'Q',Q)
