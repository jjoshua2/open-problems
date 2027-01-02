# Read-only independent tJ3 B actual generic audit. Run only after root provides actual receipt SHA.
import json,hashlib,sys,csv
from pathlib import Path
from decimal import Decimal
from fractions import Fraction as F
from collections import deque
from itertools import combinations
P=Path('/tmp/tJ3-lexical-fixture-binding-LaneB-actual-20270102');R=Path('/tmp/tJ3-lexical-fixture-binding-root-native-20270102/B');D=Path('/tmp/tJ3-lexical-fixture-binding-B-parent-direct-20270102')
h=lambda b:hashlib.sha256(b).hexdigest();H=lambda p:h(p.read_bytes());J=lambda p:json.loads(p.read_bytes());git=lambda b:hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
C=lambda x:(json.dumps(x,sort_keys=True,separators=(',',':'))+'\n').encode()
def mf(name,count):
 b=(P/name).read_bytes();d={}
 for line in b.decode().splitlines():
  v,k=line.split('  ');assert k not in d and H(P/k)==v and (P/k).is_file() and not (P/k).is_symlink() and (P/k).stat().st_nlink==1;d[k]=v
 assert len(d)==count and b==''.join(d[k]+'  '+k+'\n'for k in sorted(d)).encode();return d
def shared_transport():
 m=mf('GENERIC-FINAL.sha256',47);s=mf('PRELOCK-GENERIC.sha256',39)
 assert set(k.name for k in P.iterdir())>=set(m)|{'GENERIC-FINAL.sha256'} and all(m[k]==v for k,v in s.items())
 common={k:v for k,v in s.items()if k not in ('checker.py','SOURCE-REVIEW.md','OWNERSHIP.json')};assert len(common)==36 and h(''.join(common[k]+'  '+k+'\n'for k in sorted(common)).encode())=='81e845b72009a4e050f7ff3bb7bd919ad0837caf5569b8e3c4bcfa7fecd1f9d5'
 a=J(P/'AUTH-GENERIC.json');n=J(R/'GENERIC-NATIVE.json');rr=J(P/'GENERIC-root-receipt.json');t=J(D/'GENERIC-DIRECT-NATIVE.json');actor=J(R/'GENERIC-ACTOR-OBSERVED.json')
 assert len(sys.argv)==2 and H(D/'GENERIC-DIRECT-NATIVE.json')==sys.argv[1]
 clk=('start_ns','start_mono_ns','hard_ns','hard_mono_ns');assert all(a[k]==n[k]==rr[k]==t['clock'][k]for k in clk) and a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==120*10**9
 assert a['lane']=='B' and a['cpu']==4 and a['status']=='AUTHORIZED-GENERIC-ONLY' and a['claim_commit']=='bbd61f44370457aeaa894982764bfc8ddd777683' and a['claim_git']==git((P/'CLAIM.md').read_bytes()) and a['audit']==s['POSTCLAIM-AUDIT.json'] and a['checker_sha']==s['checker.py']=='4f020efbf388f7f4cf67b4a268eb68b2edae6d3faf3346a60082021328114210' and a['ownership_sha']==s['OWNERSHIP.json'] and a['review_sha']==s['SOURCE-REVIEW.md']=='dc812c6962335185e95b01452cefdd4e38887702226c4b9865db5269abf2d0e2' and a['prelock_sha']==H(P/'PRELOCK-GENERIC.sha256')
 assert n['native_exit']==rr['exit_code']==t['exit_code']==actor['exit_code']==0 and all(z['status']=='PASS' and z['guard_stop'] is None for z in(n,rr,t,actor)) and n['remaining_processes']==t['remaining_processes']==actor['remaining_processes']==[]
 assert a['start_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<=t['observed_exit_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_monotonic_ns']<=t['observed_exit_monotonic_ns']<a['hard_mono_ns']
 assert 0<n['wait4_HWM']<=n['aggregate_HWM']<128<<20 and 0<n['peak_AS']<=128<<20 and 0<n['peak_RSS']<128<<20 and 0<n['peak_scratch']<16<<20 and 0<n['native_cpu_s']<=120 and n['samples']==n['proc_samples']==n['limit_samples']>0 and n['core_limits']==[0,0]
 assert 0<t['wait4_HWM_bytes']+t['root_parent_HWM_bytes']<128<<20 and 0<t['peak_AS_bytes']<=128<<20 and 0<t['peak_RSS_bytes']<128<<20 and 0<t['peak_owned_bytes']<14<<20 and t['samples']>0 and t['outer_core_limits']==[0,0] and t['outer_cpu_limit']==[120,120]
 assert n['auth_sha']==rr['authorization_sha']==H(P/'AUTH-GENERIC.json') and n['prelock_sha']==rr['prelock_sha']==H(P/'PRELOCK-GENERIC.sha256') and n['stderr_sha']==H(P/'GENERIC.stderr') and n['stdout_sha']==H(P/'GENERIC.stdout') and (P/'GENERIC.stderr').read_bytes()==b'' and n['monitor_sha']==H(P/'GENERIC-monitor.json')==H(R/'GENERIC-MONITOR.jsonl')
 assert rr['native_sha']==H(R/'GENERIC-NATIVE.json') and rr['result_sha']==H(P/'GENERIC.json') and actor['disposition_sha']==t['disposition_sha']==H(R/'GENERIC-DISPOSITION.json') and actor['controller_sha']==t['controller_sha']==H(Path('/tmp/tJ3-lexical-fixture-binding-root-controller-active-v1.py'))
 assert t['monitor_sha']==H(D/'GENERIC-MONITOR.jsonl') and t['stdout_sha']==H(D/'GENERIC.stdout') and t['stderr_sha']==H(D/'GENERIC.stderr')
 inn=[json.loads(l)for l in (R/'GENERIC-MONITOR.jsonl').read_text().splitlines()];out=[json.loads(l)for l in (D/'GENERIC-MONITOR.jsonl').read_text().splitlines()]
 assert len(inn)==n['samples'] and len(out)==t['samples']
 for v in inn:
  assert v['child_limits']==[[128<<20,128<<20],[16<<20,16<<20],[120,120],[0,0]] and v['AS']==sum(w[3]for w in v['processes']) and v['RSS']==sum(w[4]for w in v['processes']) and 0<v['AS']<=128<<20 and 0<v['RSS']<128<<20 and v['owned_bytes']<16<<20
 for v in out:
  assert set(v['core_limits'])=={str(w[0])for w in v['tree']} and all(x==[0,0] for x in v['core_limits'].values()) and v['as_bytes']==sum(w[2]for w in v['tree']) and v['rss_bytes']==sum(w[3]for w in v['tree']) and 0<v['as_bytes']<=128<<20 and 0<v['rss_bytes']<128<<20 and v['owned_bytes']<14<<20
 assert [max(v[k]for v in inn) for k in ('AS','RSS','owned_bytes')]==[n[k]for k in ('peak_AS','peak_RSS','peak_scratch')] and [max(v[k]for v in out)for k in ('as_bytes','rss_bytes','owned_bytes')]==[t[k]for k in ('peak_AS_bytes','peak_RSS_bytes','peak_owned_bytes')]
 g=J(P/'GENERIC.json');b=J(P/'GENERIC-PILOT.json');assert g['status']==b['status']=='PASS' and g['pilot_sha']==H(P/'GENERIC-PILOT.json') and g['pilot_bytes']==(P/'GENERIC-PILOT.json').stat().st_size
 spec=J(P/'CONTROLS.json');assert g['controls']==[x['name']for x in spec] and len(spec)==len(b['control_evidence'])==41
 for x,y in zip(spec,b['control_evidence']):
  assert y['name']==x['name'] and y['expected']==y['actual']==x['expected'] and y['status']=='PASS' and x['expected']in [z['reason']for z in y['subchecks']]
  assert all(z['status']==('ACCEPT' if z['reason']=='ACCEPT' else 'REJECT') and z['reason'] in ('ACCEPT',x['expected'])for z in y['subchecks'])
 Q=2*(3*max(x['proof_ns']for x in g['pilots'])+6*max(x['ingress_ns']for x in g['pilots'])+3*max(x['writer_ns']for x in g['pilots']))+10**10
 e=max(n['observed_exit_epoch_ns']-a['start_ns'],n['observed_exit_monotonic_ns']-a['start_mono_ns']);assert Q==g['qualification_ns']==rr['qualification_ns'] and 0<g['elapsed_ns']<=e==rr['elapsed_ns']<60*10**9 and e+Q<120*10**9
 proj=sum((P/k).stat().st_size for k in set(s)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr','GENERIC-PILOT.json'})+3*max(x['bytes']for x in g['pilots'])+131072;assert proj==g['projected_bytes']<14<<20
 print('PASS native+outer CORE/CPU limits all samples, 41 controls',sum(len(x['subchecks'])for x in b['control_evidence']),'Q',Q,'elapsed',e,'projection',proj,'final',H(P/'GENERIC-FINAL.sha256'),'native',H(R/'GENERIC-NATIVE.json'),'root',H(P/'GENERIC-root-receipt.json'),'actor',H(R/'GENERIC-ACTOR-OBSERVED.json'))
 return g,b
def archive():
 a=J(P/'ROSTER.json')['archive_geometry'];names=['ARCHIVE-GEOMETRY.json','ARCHIVE-SOURCES.json','ARCHIVE-INDEPENDENT-AUDIT.md','ARCHIVE-ALTERNATE.js','ARCHIVE-INDEPENDENT-MANIFEST.json','ARCHIVE-SOURCE-CHECKS.json','ARCHIVE-AUTHOR-MANIFEST.json'];dep={}
 assert len(a)==7
 for x,k in zip(a,names):
  z=(P/k).read_bytes();assert git(z)==x['git'] and h(z)==x['sha'] and len(z)==x['bytes'];dep[k]=h(z)
 au=J(P/names[-1]);im=J(P/names[4]);assert au['geometry.json']==a[0]['git'] and au['sources.json']==a[1]['git'] and im['verdict']=='PASS' and im['author']==a[-1]['git']
 assert all(im['files'][q]==a[i]['git']for i,q in ((2,'INDEPENDENT_AUDIT.md'),(3,'alternate.js'),(5,'source-checks.json')))
 return dep
def graph_rect(Lx,Ly):
 co=[[i,j]for i in range(Lx)for j in range(Ly)]
 e=set()
 for i,j in co:
  e.add(tuple(sorted((i*Ly+j,((i+1)%Lx)*Ly+j))))
  if j<Ly-1:e.add((i*Ly+j,i*Ly+j+1))
 return co,[list(x)for x in sorted(e)]
def graph_hex(syn):
 base=[(2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)]
 centers=[(0,0),(3,1)] if syn else [(0,0),(3,1),(0,2),(-3,1),(-3,-1),(0,-2),(3,-1)]
 fs=[[(a+x,b+y)for a,b in base]for x,y in centers];co=sorted(set(sum(fs,[])));ids={v:i for i,v in enumerate(co)}
 faces=[[ids[x]for x in f]for f in fs];E={tuple(sorted((f[k],f[(k+1)%6])))for f in faces for k in range(6)}
 # Independent coordinate metric is only a consistency check against constructed face union.
 assert E=={(i,j)for i,j in combinations(range(len(co)),2)if (co[i][0]-co[j][0])**2+3*(co[i][1]-co[j][1])**2==4}
 return [list(v)for v in co],[list(v)for v in sorted(E)],faces
def lex_certificate(N,E,m,rec):
 # Replay actual certificate decisions with exact all residual graph memberships; no matching code reused.
 es=[tuple(v)for v in E];adj={i:set()for i in range(N)}
 for a,b in es:adj[a].add(b);adj[b].add(a)
 color={}
 for i in range(N):
  if i in color:continue
  color[i]=0;q=deque([i])
  while q:
   a=q.popleft()
   for b in adj[a]:
    if b in color:assert color[b]!=color[a]
    else:color[b]=1-color[a];q.append(b)
 rem=set(range(N));got=[];j=0
 while rem:
  for e in es:
   if not set(e)<=rem:continue
   x=rec[j];j+=1;assert tuple(x['edge'])==e
   rest=rem-set(e);ee={k for k in es if k>e and set(k)<=rest};cert=x['certificate']
   if cert['kind']=='MATCH':
    mm=list(map(tuple,cert['edges']));assert all(k in ee for k in mm) and sorted(k for v in mm for k in v)==sorted(rest)
    got.append(list(e));rem=rest;break
   else:
    assert cert['kind']=='HALL';s=set(cert['S']);t=set(cert['T']);assert s and len(s)==len(cert['S']) and len(t)==len(cert['T']) and s<=rest and len({color[k]for k in s})==1
    nei={b if a in s else a for a,b in ee if a in s or b in s};assert t==nei and len(t)<len(s)
  else:raise AssertionError('no feasible edge')
 assert j==len(rec) and got==m and sorted(x for p in m for x in p)==list(range(N))
def row(v,r,syn,dep):
 N=v['N'];nu=v['N_up'];nd=v['N_dn'];lat=r['lattice'];p=v['proof'];par=r['params']
 assert N==r['n_sites'] and v['id']==r['id'] and nu==par['N_up'] and nd==par['N_dn'] and v['boundary']==r['boundary'] and F(v['J'])==F(str(par['J']))>0 and F(v['t'])==1 and par['nn_term'] is True
 assert p['archive_dependency']==dep
 if lat.startswith('rectangular'):
  Lx,Ly=map(int,lat.split('-')[1].split('x'));co,E=graph_rect(Lx,Ly)
  m=[[x*Ly+y,(x+1)*Ly+y]for x in range(0,Lx,2)for y in range(Ly)]
  assert v['matching']==m and p['faces']==p['lex_certificates']==[]
  if syn:lex_certificate(N,E,p['stress_matching'],p['stress_certificates'])
  else:assert p['stress_matching']==p['stress_certificates']==[]
 else:
  co,E,faces=graph_hex(syn);assert {tuple(sorted(x))for x in p['faces']}=={tuple(sorted(x))for x in faces}
  lex_certificate(N,E,v['matching'],p['lex_certificates']);m=v['matching'];assert p['stress_matching']==p['stress_certificates']==[]
 assert v['coords']==co and v['edges']==E and sorted(x for e in m for x in e)==list(range(N)) and all(e in E for e in m)
 blocks=[[*e,'SINGLET' if i<nd else 'SINGLE_UP' if i==nd and nu>nd else 'EMPTY']for i,e in enumerate(m)];assert v['blocks']==blocks
 occupied={k for u,w,t in blocks for k in ((u,w)if t=='SINGLET'else (u,)if t=='SINGLE_UP'else ())};assert sorted(occupied)==v['occupied'] and len(occupied)==nu+nd
 inside={tuple(e[:2])for e in blocks if e[2]=='SINGLET'};classes=[[u,w,'INTERNAL_SINGLET'if (u,w)in inside else 'CROSS_OCCUPIED' if u in occupied and w in occupied else 'HOLE']for u,w in E];assert v['edge_classes']==classes
 # Independent spin-word basis: |up,down>−|down,up>, swap expectation−1, S·S=(Pswap/2−1/4)=-3/4; one-site density fixed.
 local=p['singlet'];amps={('u','d'):1,('d','u'):-1};norm=sum(t*t for t in amps.values());swap=F(sum(t*amps[(b,a)]for (a,b),t in amps.items()),norm)
 assert local['norm']==norm==2 and local['amplitudes']==[[6,-1],[9,1]] and F(local['spin_dot'])==swap/2-F(1,4)==F(-3,4) and F(local['density'])==1 and F(local['exchange_density'])==-1 and local['means']==[[0,0,0]]*2 and local['projected_hop']==['0']*4
 assert all(p[k] is True for k in ('projected_occupations_fixed','density_term','cross_spin_zero_at_least_one_singlet')) and p['hop_expectation']=='0'
 d=sum(x[2]=='INTERNAL_SINGLET'for x in classes);k=sum(x[2]=='CROSS_OCCUPIED'for x in classes);assert d==nd==v['singlet_count'] and k==v['occupied_cross_count'] and p['term_counts']==[d,k,len(E)-d-k]
 j=F(v['J']);bf=F(float(j));U=-min(j,bf)*(d+F(k,4));assert F(p['Jbinary'])==bf and F(p['Jlower'])==min(j,bf) and F(v['upper_total'])==U<0 and F(v['upper_physical'])==U/N and F(v['raw_lower'])==N*F(v['active_lower'])<=U and v['factor']==N and v['negative'] is True and v['lower_sanity'] is True and v['status']=='PASS'
 print('full',N,lat,'edges',len(E),'matching',len(m),'certificate replay',len(p['stress_certificates'])+len(p['lex_certificates']),'bond census PASS')
target_receipt=sys.argv[1];sys.argv[1]='d81b0a94b8951cc261b881fe379dde6ee9feb32e2ae21e1b897713f369483c98'
g,b=shared_transport();dep=archive()
fm={v['name']:v for v in J(P/'FIXTURE-MANIFEST.json')}
for i,x in zip((1,2),b['records']):
 r=x['roster'];v=x['row'];raw=x['main'].encode();o=json.loads(raw,parse_float=Decimal);f=f'FIXTURE-{i}-main.json'
 assert x['index']==i and raw==x['pin'].encode()==(P/f).read_bytes()==(P/f'FIXTURE-{i}-pin.json').read_bytes() and len(raw)==x['source_bytes']==r['source_bytes']==fm[f]['bytes'] and git(raw)==x['source_git']==r['source_git']==v['source_git']==fm[f]['git'] and h(raw)==x['source_sha']==r['source_sha']==v['source_sha']==fm[f]['sha256']
 assert o['instance_id']==r['id'] and o['model']==r['model']=='tJ' and o['n_sites']==r['n_sites'] and o['boundary']==r['boundary'] and o['lattice']==r['lattice'] and o['rows']==[{'synthetic_padding':'X'*32768}]
 assert F(o['params']['J'])==F(r['params']['J']) and all(o['params'][k]==r['params'][k]for k in ('N_up','N_dn','t','nn_term')) and r['lower']['physical_lower_exact']=='-10' and F(r['lower']['storage_total_lower_exact'])==-10*r['n_sites'] and F(v['active_lower'])==-10
 assert len(C(v))==g['pilots'][i-1]['bytes'];row(v,r,True,dep)
print('FULL tJ3 B GENERIC INDEPENDENT PASS')

# Independent target readback under the original generic clock.
m=mf('TARGET-FINAL.sha256',57);p=mf('PRELOCK-TARGET.sha256',49);gf=mf('GENERIC-FINAL.sha256',47)
assert set(k.name for k in P.iterdir())==set(m)|{'TARGET-FINAL.sha256'} and set(p)==set(gf)|{'GENERIC-FINAL.sha256','GENERIC-REVIEW.md'} and all(m[k]==v for k,v in p.items()) and all(p[k]==v for k,v in gf.items())
a=J(P/'AUTH-TARGET.json');ag=J(P/'AUTH-GENERIC.json');n=J(R/'TARGET-NATIVE.json');rr=J(R/'TARGET-root-receipt.json');t=J(D/'TARGET-DIRECT-NATIVE.json');actor=J(R/'TARGET-ACTOR-OBSERVED.json')
assert H(D/'TARGET-DIRECT-NATIVE.json')==target_receipt
clk=('start_ns','start_mono_ns','hard_ns','hard_mono_ns')
assert all(a[k]==ag[k]==n[k]==rr[k]==t['clock'][k]for k in clk) and a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==120*10**9
assert a['status']=='AUTHORIZED-TARGET-ONCE' and all(a[k]==ag[k]for k in ('claim_commit','claim_git','audit','lane','cpu','checker_sha','ownership_sha','review_sha'))
assert a['generic_final_sha']==H(P/'GENERIC-FINAL.sha256') and a['generic_review_sha']==H(P/'GENERIC-REVIEW.md')=='621312d2972c36abae4fbaafa8b01ea0fb92655ee207990a5228a45784dba2cc' and a['generic_root_receipt_sha']==H(P/'GENERIC-root-receipt.json')
assert n['native_exit']==t['exit_code']==actor['exit_code']==0 and all(z['status']=='PASS' and z['guard_stop'] is None for z in (n,t,actor)) and n['remaining_processes']==t['remaining_processes']==actor['remaining_processes']==[] and rr['status']=='PASS'
Q=g['qualification_ns'];assert a['start_ns']<=t['launch_epoch_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<=t['observed_exit_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=t['launch_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_monotonic_ns']<=t['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert a['hard_ns']-n['launch_epoch_ns']>Q and a['hard_mono_ns']-n['launch_mono_ns']>Q
assert 0<n['wait4_HWM']<=n['aggregate_HWM']<128<<20 and 0<n['native_cpu_s']+J(R/'GENERIC-NATIVE.json')['native_cpu_s']<=120 and n['samples']==n['proc_samples']==n['limit_samples']>0 and n['core_limits']==[0,0]
assert 0<t['wait4_HWM_bytes']+t['root_parent_HWM_bytes']<128<<20 and t['outer_core_limits']==[0,0] and t['outer_cpu_limit']==[120,120]
assert n['auth_sha']==rr['authorization_sha']==H(P/'AUTH-TARGET.json') and a['prelock_sha']==n['prelock_sha']==H(P/'PRELOCK-TARGET.sha256') and n['stderr_sha']==H(P/'TARGET.stderr') and n['stdout_sha']==H(P/'TARGET.stdout') and (P/'TARGET.stderr').read_bytes()==b''
assert n['monitor_sha']==rr['monitor_sha']==H(R/'TARGET-MONITOR.jsonl') and rr['native_sha']==H(R/'TARGET-NATIVE.json') and rr['result_sha']==H(P/'TARGET.json') and rr['final_sha']==H(P/'TARGET-FINAL.sha256')
assert actor['disposition_sha']==t['disposition_sha']==H(R/'TARGET-DISPOSITION.json') and actor['controller_sha']==t['controller_sha']==H(Path('/tmp/tJ3-lexical-fixture-binding-root-controller-active-v1.py'))
assert t['monitor_sha']==H(D/'TARGET-MONITOR.jsonl') and t['stdout_sha']==H(D/'TARGET.stdout') and t['stderr_sha']==H(D/'TARGET.stderr')
inn=[json.loads(l)for l in (R/'TARGET-MONITOR.jsonl').read_text().splitlines()];out=[json.loads(l)for l in (D/'TARGET-MONITOR.jsonl').read_text().splitlines()]
assert len(inn)==n['samples'] and len(out)==t['samples']
for v in inn:
 assert v['child_limits']==[[128<<20,128<<20],[16<<20,16<<20],[120,120],[0,0]] and v['AS']==sum(w[3]for w in v['processes']) and v['RSS']==sum(w[4]for w in v['processes']) and 0<v['AS']<=128<<20 and 0<v['RSS']<128<<20 and v['owned_bytes']<16<<20
for v in out:
 assert set(v['core_limits'])=={str(w[0])for w in v['tree']} and all(x==[0,0]for x in v['core_limits'].values()) and v['as_bytes']==sum(w[2]for w in v['tree']) and v['rss_bytes']==sum(w[3]for w in v['tree']) and 0<v['as_bytes']<=128<<20 and 0<v['rss_bytes']<128<<20 and v['owned_bytes']<14<<20
assert [max(v[k]for v in inn) for k in ('AS','RSS','owned_bytes')]==[n[k]for k in ('peak_AS','peak_RSS','peak_scratch')] and [max(v[k]for v in out)for k in ('as_bytes','rss_bytes','owned_bytes')]==[t[k]for k in ('peak_AS_bytes','peak_RSS_bytes','peak_owned_bytes')]
ro=J(P/'ROSTER.json');ad=J(P/'POSTCLAIM-AUDIT.json');assert ad['source_rows']==ro['rows'] and ad['all_three_absent'] is True and ad['owners_preserved'] is True
lo={r['instance']:r for r in csv.DictReader((P/'CURRENT-LOWER.csv').open())};up=(P/'CURRENT-UPPER.md').read_text()
z=J(P/'TARGET.json');assert z['status']=='PASS' and z['qualified_count']==len(z['rows'])==len(ro['rows'])==3 and z['claim_commit']==a['claim_commit'] and z['audit']==a['audit'] and z['lane']=='B'
ar=J(P/'ARCHIVE-GEOMETRY.json')['g'];co,E,fs=graph_hex(False);idx={tuple(v):i for i,v in enumerate(co)};order=[idx[tuple(v)]for v in ar['verts']];assert sorted(order)==list(range(24)) and sorted(sorted((order[u],order[v]))for u,v in ar['edges'])==E and {tuple(sorted(order[k]for k in f))for f in ar['faces']}=={tuple(sorted(f))for f in fs}
for i,r in enumerate(ro['rows']):
 f=P/f'SOURCE-{i}-main.json';raw=f.read_bytes();o=json.loads(raw,parse_float=Decimal)
 assert raw==(P/f'SOURCE-{i}-pin.json').read_bytes()==(P/f'SOURCE-{i}-old.json').read_bytes() and git(raw)==r['source_git']==r['old_pin_git'] and h(raw)==r['source_sha'] and len(raw)==r['source_bytes'] and r['official_main_pin_exact'] is True and r['old_pin_exact'] is True
 assert all(o[k]==r[k]for k in ('model','lattice','boundary','n_sites')) and o['instance_id']==r['id'] and F(o['params']['J'])==F(str(r['params']['J'])) and all(o['params'][k]==r['params'][k]for k in ('N_up','N_dn','t','nn_term'))
 assert all(lo[r['id']][k]==r['lower'][k]for k in ('physical_lower_exact','storage_total_lower_exact','storage_per_physical_factor','proof_key')) and not any(r['id']==c.strip().strip('`')for line in up.splitlines() for c in line.split('|'))
 v=J(P/f'ROW-{i}.json');a0=z['rows'][i];assert a0=={k:v[k]for k in ('id','status','upper_total','upper_physical','negative')}|{'row_sha':H(P/f'ROW-{i}.json'),'bytes':(P/f'ROW-{i}.json').stat().st_size}
 assert v['source_git']==r['source_git'] and v['source_sha']==r['source_sha'] and v['active_lower']==r['lower']['physical_lower_exact'] and v['raw_lower']==r['lower']['storage_total_lower_exact']
 row(v,r,False,dep)
 print(i,'source and physical audit PASS; singlets/cross/hole',v['proof']['term_counts'])
print('FULL tJ3 B TARGET INDEPENDENT PASS',H(P/'TARGET-FINAL.sha256'),H(R/'TARGET-NATIVE.json'),H(R/'TARGET-root-receipt.json'),H(R/'TARGET-ACTOR-OBSERVED.json'),'samples',n['samples'],t['samples'])
