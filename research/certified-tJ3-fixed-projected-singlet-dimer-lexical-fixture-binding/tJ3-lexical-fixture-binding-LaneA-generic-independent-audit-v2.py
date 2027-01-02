#!/usr/bin/env python3
"""Read-only independently reconstruct tJ3 A actual generic evidence, no checker import."""
import pathlib,json,hashlib,stat,math
from fractions import Fraction as F
from decimal import Decimal
D=pathlib.Path('/tmp/tJ3-lexical-fixture-binding-LaneA-actual-20270102')
R=pathlib.Path('/tmp/tJ3-lexical-fixture-binding-root-native-20270102/A')
P=pathlib.Path('/tmp/tJ3-lexical-fixture-binding-A-parent-direct-20270102')
X=pathlib.Path('/tmp/tJ3-lexical-fixture-binding-source-activation-20270102')
H=lambda b:hashlib.sha256(b).hexdigest()
h=lambda p:H(p.read_bytes())
git=lambda b:hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()
J=lambda p:json.loads(p.read_bytes())
C=lambda x:(json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def mani(p,base=D):
 z={}
 for l in p.read_text().splitlines():
  u,v=l.split('  ');assert v not in z and pathlib.Path(v).name==v and h(base/v)==u;z[v]=u
 return z
mf=mani(D/'GENERIC-FINAL.sha256');pre=mani(D/'PRELOCK-GENERIC.sha256');co=mani(pathlib.Path('/tmp/tJ3-lexical-fixture-binding-common-source-20270102-manifest.sha256'))
assert len(mf)==47 and len(pre)==39 and len(co)==36 and all(pre[k]==v for k,v in co.items())
assert set(x.name for x in D.iterdir())==set(mf)|{'GENERIC-FINAL.sha256'} and all(stat.S_ISREG(x.lstat().st_mode) and x.lstat().st_nlink==1 for x in D.iterdir())
a=J(D/'AUTH-GENERIC.json');g=J(D/'GENERIC.json');x=J(D/'GENERIC-PILOT.json');n=J(R/'GENERIC-NATIVE.json');p=J(P/'GENERIC-DIRECT-NATIVE.json');rr=J(D/'GENERIC-root-receipt.json');d=J(R/'GENERIC-DISPOSITION.json');rel=J(X/'RELEASE-A.json')
assert a['lane']==g['lane']==x['lane']==n['lane']==p['lane']=='A' and a['claim_commit']==g['claim_commit']==n['claim_commit']==p['claim_commit']=='bbd61f44370457aeaa894982764bfc8ddd777683'
assert g['status']==x['status']==n['status']==p['status']==rr['status']==d['status']=='PASS'
assert n['native_exit']==p['exit_code']==rr['exit_code']==0 and all(v['guard_stop']is None for v in (n,p,rr)) and n['remaining_processes']==p['remaining_processes']==[]
assert pre['checker.py']==a['checker_sha']==rel['active'] and pre['SOURCE-REVIEW.md']==a['review_sha']==rel['review'] and p['release_sha']==h(X/'RELEASE-A.json')
assert a['prelock_sha']==n['prelock_sha']==rr['prelock_sha']==h(D/'PRELOCK-GENERIC.sha256') and n['auth_sha']==rr['authorization_sha']==h(D/'AUTH-GENERIC.json')
assert rr['native_sha']==d['native_sha']==h(R/'GENERIC-NATIVE.json') and rr['result_sha']==h(D/'GENERIC.json') and d['final_sha']==h(D/'GENERIC-FINAL.sha256') and p['disposition_sha']==h(R/'GENERIC-DISPOSITION.json')
assert g['pilot_sha']==h(D/'GENERIC-PILOT.json') and g['pilot_bytes']==(D/'GENERIC-PILOT.json').stat().st_size
assert n['stderr_sha']==h(D/'GENERIC.stderr') and n['stdout_sha']==h(D/'GENERIC.stdout') and n['monitor_sha']==h(R/'GENERIC-MONITOR.jsonl')==h(D/'GENERIC-monitor.json')
assert p['monitor_sha']==h(P/'GENERIC-MONITOR.jsonl') and p['stdout_sha']==h(P/'GENERIC.stdout') and p['stderr_sha']==h(P/'GENERIC.stderr')
assert p['controller_sha']==rel['controller_sha']==h(pathlib.Path('/tmp/tJ3-lexical-fixture-binding-root-controller-active-v1.py'))
for k in ('start_ns','start_mono_ns','hard_ns','hard_mono_ns'):assert a[k]==n[k]==rr[k]==p['clock'][k]
assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==120*10**9
assert a['start_ns']<=n['launch_epoch_ns']<n['observed_exit_epoch_ns']<=p['observed_exit_epoch_ns']<a['hard_ns']
assert a['start_mono_ns']<=n['launch_mono_ns']<n['observed_exit_monotonic_ns']<=p['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert n['core_limits']==[0,0] and n['limit_samples']==n['proc_samples']>0 and p['outer_core_limits']==[0,0] and p['outer_cpu_limit']==[120,120] and 0<n['native_cpu_s']<=p['native_cpu_s']<120
assert max(n['peak_AS'],n['peak_RSS'],n['aggregate_HWM'],p['peak_AS_bytes'],p['peak_RSS_bytes'],p['wait4_HWM_bytes']+p['root_parent_HWM_bytes'])<128*2**20 and max(n['peak_scratch'],p['peak_owned_bytes'])<14*2**20
native_samples=[json.loads(l) for l in (R/'GENERIC-MONITOR.jsonl').read_text().splitlines()];outer_samples=[json.loads(l)for l in (P/'GENERIC-MONITOR.jsonl').read_text().splitlines()]
assert len(native_samples)==n['samples']>0 and len(outer_samples)==p['samples']>0 and max(v['AS']for v in native_samples)==n['peak_AS'] and max(v['RSS']for v in native_samples)==n['peak_RSS'] and all(v['child_limits']==[[128*2**20,128*2**20],[16*2**20,16*2**20],[120,120],[0,0]] for v in native_samples) and all(v['core_limits'] and all(y==[0,0] for y in v['core_limits'].values()) for v in outer_samples)
assert max(v['as_bytes']for v in outer_samples)==p['peak_AS_bytes'] and max(v['rss_bytes']for v in outer_samples)==p['peak_RSS_bytes'] and max(v['owned_bytes']for v in outer_samples)==p['peak_owned_bytes']
import csv
roster=J(D/'ROSTER.json')['rows'];ad=J(D/'POSTCLAIM-AUDIT.json');assert ad['source_rows']==roster and ad['scope']=='tJ3-fixed-projected-singlet-dimer-lexical-fixture-binding-first-upper'
lower={z['instance']:z for z in csv.DictReader((D/'CURRENT-LOWER.csv').open())};upper={l.split('|')[1].strip().strip(chr(96))for l in (D/'CURRENT-UPPER.md').read_text().splitlines()if l.startswith('|')}
for i,v in enumerate(roster):
 b=(D/f'SOURCE-{i}-main.json').read_bytes();assert b==(D/f'SOURCE-{i}-pin.json').read_bytes()==(D/f'SOURCE-{i}-old.json').read_bytes() and git(b)==v['source_git']==v['old_pin_git'] and H(b)==v['source_sha'] and len(b)==v['source_bytes'] and v['id'] not in upper and all(lower[v['id']][k]==z for k,z in v['lower'].items())
spec=J(D/'CONTROLS.json');assert g['controls']==[v['name']for v in spec] and len(spec)==len(x['control_evidence'])==41
for i,(s,v) in enumerate(zip(spec,x['control_evidence'])):
 assert v['name']==s['name'] and v['actual']==v['expected']==s['expected'] and v['status']=='PASS'
 expect=2 if s['name']=='CAPACITY-clock'else 1
 assert len(v['subchecks'])==expect and len({z['name']for z in v['subchecks']})==expect
 assert all(z['status']==('ACCEPT'if s['expected']=='ACCEPT'else 'REJECT') and z['reason']==s['expected']for z in v['subchecks'])
def metric(co):
 return [[i,j]for i,(u,v)in enumerate(co)for j,(x,y)in enumerate(co)if i<j and (x-u)**2+3*(y-v)**2==4]
def lex_audit(N,e,m,decisions):
 adj=[set()for _ in range(N)]
 for i,j in e:adj[i].add(j);adj[j].add(i)
 col={0:0};queue=[0]
 for u in queue:
  for v in sorted(adj[u]):
   if v not in col:col[v]=1-col[u];queue.append(v)
   else:assert col[v]!=col[u]
 assert len(col)==N and len(decisions)==len(e)
 rem=set(range(N));sel=[]
 for ee,z in zip(e,decisions):
  assert z['edge']==ee
  u,v=ee
  if not {u,v}<=rem:assert z['decision']=='SKIP' and z['certificate'] is None;continue
  nxt=rem-{u,v};cert=z['certificate']
  if z['decision']=='ACCEPT':
   assert sorted(sum(cert,[]))==sorted(nxt) and all(q in e for q in cert)
   sel.append(ee);rem=nxt
  else:
   assert z['decision']=='REJECT' and set(cert)=={'left','neighbors'}
   S=set(cert['left']);T=set(cert['neighbors']);assert S<=nxt and all(col[k]==0 for k in S) and T==set.union(set(),*(adj[k]&nxt for k in S)) and len(T)<len(S)
 assert not rem and sel==m and sorted(sum(m,[]))==list(range(N))
def check_local(v):
 # Direct normalized spin product basis, independent from CAR source.
 ans={'SINGLET':(2,[F(1),F(1)],F(-3,4),F(1),F(-1),[[0,0,0],[0,0,0]]),'SINGLE_UP':(1,[F(1),F(0)],F(0),F(0),F(0),[[0,0,F(1,2)],[0,0,0]]),'EMPTY':(1,[F(0),F(0)],F(0),F(0),F(0),[[0,0,0],[0,0,0]])}
 assert set(v)==set(ans)
 for k,(norm,den,dot,nn,bond,means) in ans.items():
  z=v[k];assert z['norm']==norm and list(map(F,z['density']))==den and F(z['spin_dot'])==dot and F(z['nn'])==nn and F(z['bond'])==bond and [[F(x)for x in a]for a in z['means']]==means and list(map(F,z['hopping']))==[0]*4
for i,z in zip((1,2),x['records']):
 r=z['row'];assert z['index']==i and r['status']=='PASS' and r['negative']is True and r['lower_sanity']is True
 b=z['main'].encode();assert b==z['pin'].encode()==(D/f'FIXTURE-{i}-main.json').read_bytes()==(D/f'FIXTURE-{i}-pin.json').read_bytes()and len(b)==z['source_bytes'] and git(b)==z['source_git']==r['source_git']and H(b)==z['source_sha']==r['source_sha']
 raw=json.loads(b,parse_float=Decimal);assert F(z['roster']['params']['J'])==F(raw['params']['J']);j=F(raw['params']['J']);jl=min(j,F(float(j)));N=raw['n_sites'];nu=raw['params']['N_up'];nd=raw['params']['N_dn'];assert (r['N'],r['N_up'],r['N_dn'],r['boundary'])==(N,nu,nd,raw['boundary']) and raw['rows']==[{'synthetic_padding':'X'*32768}] and F(r['J'])==j and F(r['proof']['Jbinary'])==F(float(j)) and F(r['proof']['Jlower'])==jl
 proof=r['proof'];check_local(proof['local_states'])
 for name,v in proof['provenance']['roles'].items():assert H((D/name).read_bytes())==v==pre[name]
 if i==1:
  Lx=Ly=12;coords=[[u,v]for u in range(Lx)for v in range(Ly)]
  e=[]
  for k,(u,v) in enumerate(coords):
   for l,(a0,b0) in enumerate(coords):
    if k<l and ((v==b0 and (a0-u)%Lx in (1,Lx-1))or(u==a0 and abs(v-b0)==1)):e.append([k,l])
  assert len(e)==276 and r['matching']==sorted([u*Ly+v,(u+1)*Ly+v]for u in range(0,Lx,2)for v in range(Ly))
  lex_audit(N,e,proof['rectangle_lex_stress']['matching'],proof['rectangle_lex_stress']['decisions'])
 else:
  B=[(2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)]
  faces=[[(u+a0,v+b0)for u,v in B]for a0,b0 in ((0,0),(3,1))];coords=[list(v)for v in sorted(set(sum(faces,[])))];e=metric(coords)
  assert len(e)==11 and sorted(sorted(coords.index(list(p0))for p0 in face)for face in faces)==sorted(sorted(face)for face in proof['faces'])
  lex_audit(N,e,r['matching'],proof['lex_decisions'])
 assert r['coords']==coords and r['edges']==e
 blocks=[[u,v,'SINGLET'if k<nd else 'SINGLE_UP'if k==nd and nu>nd else 'EMPTY']for k,(u,v) in enumerate(r['matching'])]
 assert blocks==r['blocks'];occ={x for u,v,t in blocks for x in ([u,v]if t=='SINGLET'else [u]if t=='SINGLE_UP'else [])};assert sorted(occ)==r['occupied']and len(occ)==nu+nd
 internal={tuple((u,v))for u,v,t in blocks if t=='SINGLET'};classes=[[u,v,'INTERNAL_SINGLET'if (u,v)in internal else 'CROSS_OCCUPIED'if u in occ and v in occ else 'HOLE']for u,v in e];assert r['edge_classes']==classes
 cnum=sum(q[2]=='CROSS_OCCUPIED'for q in classes);assert nd==r['singlet_count'] and cnum==r['occupied_cross_count']
 hap={}
 for u,v in e:
  k=(int(u in occ),int(v in occ));name=''.join(map(str,k));attempt=blocked=changed=0
  # on fixed site occupancy: each occupied site has two possible spins; four directed spin hops
  for _ in range(2**sum(k)):
   attempt+=4
   if sum(k)==1:changed+=1;blocked+=3
   else:blocked+=4
  hap[name]=dict(attempts=attempt,blocked=blocked,changed=changed)
 assert proof['hop_mask_cases']==hap and proof['pair_hopping_zero']is True
 U=-jl*(nd+F(cnum,4));assert F(r['upper_total'])==U and F(r['upper_physical'])==U/N and F(r['active_lower'])==-10 and F(r['raw_lower'])==-10*N and r['factor']==N and -10<=U/N<0
 assert g['pilots'][i-1]['bytes']==len(C(r))
Q=2*(3*max(v['proof_ns']for v in g['pilots'])+6*max(v['ingress_ns']for v in g['pilots'])+3*max(v['writer_ns']for v in g['pilots']))+10**10
assert g['qualification_ns']==rr['qualification_ns']==Q and 0<g['elapsed_ns']<60*10**9 and rr['elapsed_ns']+Q<120*10**9
assert g['projected_bytes']==sum((D/k).stat().st_size for k in set(pre)|{'AUTH-GENERIC.json','PRELOCK-GENERIC.sha256','GENERIC.stdout','GENERIC.stderr','GENERIC-PILOT.json'})+3*max(v['bytes']for v in g['pilots'])+131072<14*2**20
print('PASS tJ3 A read-only generic',h(D/'GENERIC-FINAL.sha256'),h(P/'GENERIC-DIRECT-NATIVE.json'),Q,g['projected_bytes'],sum(len(z['subchecks'])for z in x['control_evidence']))
