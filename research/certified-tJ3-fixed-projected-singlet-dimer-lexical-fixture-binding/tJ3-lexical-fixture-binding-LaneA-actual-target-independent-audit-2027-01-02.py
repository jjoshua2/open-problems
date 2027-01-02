#!/usr/bin/env python3
"""Read-only independently reconstruct tJ3 A actual target evidence, no checker import."""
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
gf=mani(D/'GENERIC-FINAL.sha256'); pre=mani(D/'PRELOCK-TARGET.sha256'); mf=mani(D/'TARGET-FINAL.sha256')
assert len(gf)==47 and len(pre)==49 and len(mf)==57
assert set(pre)==set(gf)|{'GENERIC-FINAL.sha256','GENERIC-REVIEW.md'} and all(pre[k]==v for k,v in gf.items())
assert set(mf)==set(pre)|{'PRELOCK-TARGET.sha256','AUTH-TARGET.json','TARGET.stdout','TARGET.stderr','ROW-0.json','ROW-1.json','ROW-2.json','TARGET.json'} and all(mf[k]==v for k,v in pre.items())
assert set(x.name for x in D.iterdir())==set(mf)|{'TARGET-FINAL.sha256'} and all(stat.S_ISREG(x.lstat().st_mode) and x.lstat().st_nlink==1 for x in D.iterdir())
a=J(D/'AUTH-TARGET.json'); ag=J(D/'AUTH-GENERIC.json'); t=J(D/'TARGET.json'); n=J(R/'TARGET-NATIVE.json'); p=J(P/'TARGET-DIRECT-NATIVE.json'); rr=J(R/'TARGET-root-receipt.json'); d=J(R/'TARGET-DISPOSITION.json'); rel=J(X/'RELEASE-A.json')
assert all(z['lane']=='A' and z['claim_commit']=='bbd61f44370457aeaa894982764bfc8ddd777683' for z in (a,ag,t,n,p,rr))
assert a['status']=='AUTHORIZED-TARGET-ONCE' and all(z['status']=='PASS' for z in (t,n,p,rr,d))
assert n['native_exit']==p['exit_code']==0 and n['guard_stop'] is p['guard_stop'] is None and n['remaining_processes']==p['remaining_processes']==[]
assert a['generic_final_sha']==h(D/'GENERIC-FINAL.sha256')=='1e05dafcb4532dd5499ac0f780143f8486dc80bab7eff007f3d8561ec4eb2792'
assert a['generic_review_sha']==h(D/'GENERIC-REVIEW.md')=='04eba69ce69d7d6930d0507f2a063b255a7492d6723690ca1d4ac58f80c7c178'
assert a['generic_root_receipt_sha']==h(D/'GENERIC-root-receipt.json') and a['ownership_sha']==h(D/'OWNERSHIP.json')
assert pre['checker.py']==a['checker_sha']==rel['active'] and pre['SOURCE-REVIEW.md']==a['review_sha']==rel['review'] and p['release_sha']==h(X/'RELEASE-A.json')
assert a['prelock_sha']==n['prelock_sha']==h(D/'PRELOCK-TARGET.sha256') and n['auth_sha']==rr['authorization_sha']==h(D/'AUTH-TARGET.json')
assert rr['native_sha']==d['native_sha']==h(R/'TARGET-NATIVE.json') and rr['result_sha']==h(D/'TARGET.json') and rr['final_sha']==d['final_sha']==h(D/'TARGET-FINAL.sha256') and p['disposition_sha']==h(R/'TARGET-DISPOSITION.json')
assert n['stderr_sha']==h(D/'TARGET.stderr') and n['stdout_sha']==h(D/'TARGET.stdout') and n['monitor_sha']==rr['monitor_sha']==h(R/'TARGET-MONITOR.jsonl')
assert p['monitor_sha']==h(P/'TARGET-MONITOR.jsonl') and p['stdout_sha']==h(P/'TARGET.stdout') and p['stderr_sha']==h(P/'TARGET.stderr')
assert p['controller_sha']==rel['controller_sha']==h(pathlib.Path('/tmp/tJ3-lexical-fixture-binding-root-controller-active-v1.py'))
for k in ('start_ns','start_mono_ns','hard_ns','hard_mono_ns'):assert a[k]==ag[k]==n[k]==rr[k]==p['clock'][k]
assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==120*10**9
Q=J(D/'GENERIC.json')['qualification_ns']
assert J(R/'GENERIC-NATIVE.json')['observed_exit_epoch_ns']<p['launch_epoch_ns']<=n['launch_epoch_ns']<n['observed_exit_epoch_ns']<=p['observed_exit_epoch_ns']<a['hard_ns']
assert J(R/'GENERIC-NATIVE.json')['observed_exit_monotonic_ns']<p['launch_mono_ns']<=n['launch_mono_ns']<n['observed_exit_monotonic_ns']<=p['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert n['launch_epoch_ns']+Q<a['hard_ns'] and n['launch_mono_ns']+Q<a['hard_mono_ns']
assert n['core_limits']==[0,0] and n['limit_samples']==n['proc_samples']>0 and p['outer_core_limits']==[0,0] and p['outer_cpu_limit']==[120,120] and 0<n['native_cpu_s']<=p['native_cpu_s']<120
assert max(n['peak_AS'],n['peak_RSS'],n['aggregate_HWM'],p['peak_AS_bytes'],p['peak_RSS_bytes'],p['wait4_HWM_bytes']+p['root_parent_HWM_bytes'])<128*2**20 and max(n['peak_scratch'],p['peak_owned_bytes'])<14*2**20
native_samples=[json.loads(l) for l in (R/'TARGET-MONITOR.jsonl').read_text().splitlines()];outer_samples=[json.loads(l)for l in (P/'TARGET-MONITOR.jsonl').read_text().splitlines()]
assert len(native_samples)==n['samples']>0 and len(outer_samples)==p['samples']>0 and max(v['AS']for v in native_samples)==n['peak_AS'] and max(v['RSS']for v in native_samples)==n['peak_RSS'] and all(v['child_limits']==[[128*2**20,128*2**20],[16*2**20,16*2**20],[120,120],[0,0]] for v in native_samples) and all(v['core_limits'] and all(y==[0,0] for y in v['core_limits'].values()) for v in outer_samples)
assert max(v['as_bytes']for v in outer_samples)==p['peak_AS_bytes'] and max(v['rss_bytes']for v in outer_samples)==p['peak_RSS_bytes'] and max(v['owned_bytes']for v in outer_samples)==p['peak_owned_bytes']
import csv
roster=J(D/'ROSTER.json')['rows'];ad=J(D/'POSTCLAIM-AUDIT.json');assert ad['source_rows']==roster and ad['scope']=='tJ3-fixed-projected-singlet-dimer-lexical-fixture-binding-first-upper'
lower={z['instance']:z for z in csv.DictReader((D/'CURRENT-LOWER.csv').open())};upper={l.split('|')[1].strip().strip(chr(96))for l in (D/'CURRENT-UPPER.md').read_text().splitlines()if l.startswith('|')}
for i,v in enumerate(roster):
 b=(D/f'SOURCE-{i}-main.json').read_bytes();assert b==(D/f'SOURCE-{i}-pin.json').read_bytes()==(D/f'SOURCE-{i}-old.json').read_bytes() and git(b)==v['source_git']==v['old_pin_git'] and H(b)==v['source_sha'] and len(b)==v['source_bytes'] and v['id'] not in upper and all(lower[v['id']][k]==z for k,z in v['lower'].items())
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
for i,v in enumerate(roster):
 r=J(D/f'ROW-{i}.json'); raw=json.loads((D/f'SOURCE-{i}-main.json').read_bytes(),parse_float=Decimal)
 j=F(raw['params']['J']);jl=min(j,F(float(j)));N=raw['n_sites'];nu=raw['params']['N_up'];nd=raw['params']['N_dn']
 assert raw['model']=='tJ' and raw['params']['nn_term'] is True and raw['params']['t']==1 and r['t']=='1'
 assert (r['id'],r['N'],r['N_up'],r['N_dn'],r['boundary'])==(raw['instance_id'],N,nu,nd,raw['boundary'])
 assert r['id']==v['id'] and (r['source_git'],r['source_sha'])==(v['source_git'],v['source_sha']) and F(r['J'])==j
 proof=r['proof'];check_local(proof['local_states'])
 assert F(proof['Jbinary'])==F(float(j)) and F(proof['Jlower'])==jl
 for name,hh in proof['provenance']['roles'].items():assert h(D/name)==hh==pre[name]
 assert proof['provenance']['scope']=='GEOMETRY-ONLY-NO-OLD-ENERGY'
 if i<2:
  base=[(2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1)]
  centers=[(0,0),(3,1),(0,2),(-3,1),(-3,-1),(0,-2),(3,-1)]
  faces=[[(u+x,v+y) for u,v in base]for x,y in centers]
  coords=[list(v)for v in sorted(set(sum(faces,[])))];e=metric(coords)
  assert len(e)==30 and len(coords)==24 and sorted(sorted(coords.index(list(p0))for p0 in face)for face in faces)==sorted(sorted(face)for face in proof['faces'])
  lex_audit(N,e,r['matching'],proof['lex_decisions'])
 else:
  Lx,Ly=6,16;coords=[[u,v]for u in range(Lx)for v in range(Ly)]
  e=[[k,l]for k,(u,v)in enumerate(coords)for l,(x,y)in enumerate(coords)if k<l and ((v==y and (x-u)%Lx in (1,Lx-1))or(u==x and abs(y-v)==1))]
  assert len(e)==186 and r['matching']==sorted([u*Ly+v,(u+1)*Ly+v]for u in range(0,Lx,2)for v in range(Ly))
 assert r['coords']==coords and r['edges']==e
 blocks=[[u,v,'SINGLET'if k<nd else 'SINGLE_UP'if k==nd and nu>nd else 'EMPTY']for k,(u,v) in enumerate(r['matching'])]
 assert blocks==r['blocks'];occ={x for u,v,t0 in blocks for x in ([u,v]if t0=='SINGLET'else [u]if t0=='SINGLE_UP'else [])};assert sorted(occ)==r['occupied']and len(occ)==nu+nd
 internal={tuple((u,v))for u,v,t0 in blocks if t0=='SINGLET'};classes=[[u,v,'INTERNAL_SINGLET'if (u,v)in internal else 'CROSS_OCCUPIED'if u in occ and v in occ else 'HOLE']for u,v in e];assert r['edge_classes']==classes
 cnum=sum(q[2]=='CROSS_OCCUPIED'for q in classes);assert nd==r['singlet_count'] and cnum==r['occupied_cross_count']
 hap={}
 for u,v in e:
  k=(int(u in occ),int(v in occ));name=''.join(map(str,k));attempt=blocked=changed=0
  for _ in range(2**sum(k)):
   attempt+=4
   if sum(k)==1:changed+=1;blocked+=3
   else:blocked+=4
  hap[name]=dict(attempts=attempt,blocked=blocked,changed=changed)
 assert proof['hop_mask_cases']==hap and proof['pair_hopping_zero']is True
 U=-jl*(nd+F(cnum,4));assert F(r['upper_total'])==U and F(r['upper_physical'])==U/N and F(r['active_lower'])==F(roster[i]['lower']['physical_lower_exact']) and F(r['raw_lower'])==F(roster[i]['lower']['storage_total_lower_exact']) and r['factor']==N and F(r['active_lower'])<=U/N<0
 assert r['status']=='PASS' and r['negative'] is r['lower_sanity'] is True
 assert t['rows'][i]==dict(bytes=len(C(r)),id=r['id'],negative=True,row_sha=h(D/f'ROW-{i}.json'),status='PASS',upper_physical=r['upper_physical'],upper_total=r['upper_total'])
 print(r['id'],len(e),nd,cnum,U,U/N)
assert t['qualified_count']==len(t['rows'])==3
print('PASS',h(D/'TARGET-FINAL.sha256'),h(P/'TARGET-DIRECT-NATIVE.json'),h(R/'TARGET-NATIVE.json'))
