import json,hashlib,tarfile,io,csv
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
P=Path('/tmp/J1J2-six-highJ-diagonal4x4-dependent-upper-LaneB-actual-20270102');R=Path('/tmp/J1J2-six-highJ-diagonal4x4-dependent-upper-root-native-20270102/B');D=Path('/tmp/J1J2-six-highJ-diagonal4x4-dependent-upper-B-parent-direct-20270102')
h=lambda b:hashlib.sha256(b).hexdigest();H=lambda p:h(p.read_bytes());J=lambda p:json.loads(p.read_bytes());git=lambda b:hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def mf(n,k):
 b=(P/n).read_bytes();d={}
 for l in b.decode().splitlines():
  v,x=l.split('  ',1);assert x not in d and H(P/x)==v;d[x]=v
 assert len(d)==k and b==''.join(d[x]+'  '+x+'\n'for x in sorted(d)).encode()
 return d
m=mf('GENERIC-FINAL.sha256',45);s=mf('PRELOCK-GENERIC.sha256',37)
tm=mf('TARGET-FINAL.sha256',58);tp=mf('PRELOCK-TARGET.sha256',47)
assert set(x.name for x in P.iterdir())==set(tm)|{'TARGET-FINAL.sha256'} and all(tm[k]==v for k,v in m.items()) and all(tm[k]==v for k,v in tp.items())
common={k:v for k,v in s.items()if k not in ('checker.py','SOURCE-REVIEW.md','OWNERSHIP.json')}
assert len(common)==34 and h(''.join(common[k]+'  '+k+'\n'for k in sorted(common)).encode())=='db073326e74e51d043b0ba53c43f394be3a9e0e763b442d48976935cbaf7eefc'
a=J(P/'AUTH-GENERIC.json');n=J(R/'GENERIC-NATIVE.json');rr=J(P/'GENERIC-root-receipt.json');t=J(D/'GENERIC-DIRECT-NATIVE.json');actor=J(R/'GENERIC-ACTOR-OBSERVED.json')
clk=('start_ns','start_mono_ns','hard_ns','hard_mono_ns');assert all(a[k]==n[k]==rr[k]==t['clock'][k]for k in clk) and a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==120*10**9
assert a['lane']=='B' and a['cpu']==4 and a['checker_sha']==s['checker.py'] and a['ownership_sha']==s['OWNERSHIP.json'] and a['review_sha']==s['SOURCE-REVIEW.md'] and a['prelock_sha']==H(P/'PRELOCK-GENERIC.sha256')
assert n['native_exit']==rr['exit_code']==t['exit_code']==actor['exit_code']==0 and all(z['status']=='PASS' and z['guard_stop']is None for z in(n,rr,t,actor)) and n['remaining_processes']==t['remaining_processes']==actor['remaining_processes']==[]
assert a['start_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<=t['observed_exit_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_monotonic_ns']<=t['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert 0<n['wait4_HWM']<=n['aggregate_HWM']<128<<20 and 0<n['peak_AS']<=128<<20 and 0<n['peak_RSS']<128<<20 and 0<n['peak_scratch']<16<<20 and 0<n['native_cpu_s']<=60 and n['samples']>0 and n['proc_samples']>0
assert 0<t['wait4_HWM_bytes']+t['root_parent_HWM_bytes']<128<<20 and 0<t['peak_AS_bytes']<=128<<20 and 0<t['peak_RSS_bytes']<128<<20 and 0<t['peak_owned_bytes']<14<<20 and t['samples']>0
assert n['auth_sha']==rr['authorization_sha']==H(P/'AUTH-GENERIC.json') and n['prelock_sha']==rr['prelock_sha']==H(P/'PRELOCK-GENERIC.sha256') and n['stderr_sha']==H(P/'GENERIC.stderr') and n['stdout_sha']==H(P/'GENERIC.stdout') and (P/'GENERIC.stderr').read_bytes()==b'' and n['monitor_sha']==H(P/'GENERIC-monitor.json')==H(R/'GENERIC-MONITOR.jsonl')
assert rr['native_sha']==H(R/'GENERIC-NATIVE.json') and rr['result_sha']==H(P/'GENERIC.json') and actor['disposition_sha']==t['disposition_sha']==H(R/'GENERIC-DISPOSITION.json') and actor['controller_sha']==t['controller_sha']
g=J(P/'GENERIC.json');b=J(P/'GENERIC-PILOT.json');assert g['status']==b['status']=='PASS' and g['pilot_sha']==H(P/'GENERIC-PILOT.json') and g['pilot_bytes']==(P/'GENERIC-PILOT.json').stat().st_size
spec=J(P/'CONTROLS.json');assert g['controls']==[x['name']for x in spec] and len(spec)==len(b['control_evidence'])==38
for x,y in zip(spec,b['control_evidence']):
 assert y['name']==x['name'] and y['expected']==y['actual']==x['expected'] and y['status']=='PASS' and x['expected']in [z['reason']for z in y['subchecks']]
 assert all(z['status']==('ACCEPT' if z['reason']=='ACCEPT' else 'REJECT') and z['reason'] in ('ACCEPT',x['expected'])for z in y['subchecks'])
d=b['donor_dependency'];assert d['archive_sha']==H(P/'DONOR-INDEPENDENT.tar.gz')
with tarfile.open(P/'DONOR-INDEPENDENT.tar.gz')as q:
 z={v.name:q.extractfile(v).read()for v in q.getmembers()if v.isfile()};assert len(z)==9 and len(q.getmembers())==9 and h(z['SHA256SUMS'])==d['manifest_sha'];assert {k:h(v)for k,v in z.items()if k!='SHA256SUMS'}==d['members'];assert {k:v for v,k in [l.split('  ',1)for l in z['SHA256SUMS'].decode().splitlines()]}==d['members']
 assert z['fresh8neg.log']==(P/'DONOR-REPLAY.log').read_bytes() and 'Fixed Sz and complement invariant' in z['AUDIT.md'].decode() and 'negative direct vector contraction completed' in z['AUDIT.md'].decode()
for k,v in d['source_packet'].items():assert H(P/k)==v
M=J(P/'DONOR-MANIFEST.json')['results'];assert M==json.loads((P/'DONOR-REPLAY.log').read_bytes()[5:]);B4=F(M['local_K_num'],64*M['norm']);assert B4==F(d['B4']) and d['norm']==M['norm'] and d['pauli_numerator']==M['local_K_num'] and d['q_sha']==M['q_sha'] and d['symmetry']=={'Mz':'0','complement_even':True,'real':True,'zero_means':True}
def local(z):
 q=dict(z['amplitudes']);N=z['n'];norm=sum(v*v for v in q.values());assert norm==z['norm'] and z['means']==[[0,0,0]]*N
 for i in range(N):
  assert sum(v*v*(1-2*((k>>i)&1))for k,v in q.items())==0 and sum(v*q.get(k^(1<<i),0)for k,v in q.items())==0
 for i,j,vec,total in z['Pauli']:
  z0=sum(v*v*(1-2*((k>>i)&1))*(1-2*((k>>j)&1))for k,v in q.items())
  x=sum(v*q.get(k^(1<<i)^(1<<j),0)for k,v in q.items())
  y=sum(-v*(1-2*((k>>i)&1))*(1-2*((k>>j)&1))*q.get(k^(1<<i)^(1<<j),0)for k,v in q.items())
  swap=sum(v*(2*q.get(k^((1<<i)|(1<<j)) if ((k>>i)^(k>>j))&1 else k,0)-v)for k,v in q.items())
  assert list(map(F,vec))==[F(x,norm),F(y,norm),F(z0,norm)] and F(total)==F(swap,norm)==F(x+y+z0,norm)
 assert len(z['Pauli'])==N*(N-1)//2
def row(v,L,bc):
 N=L*L;J2=F(v['J2']);assert v['N']==N and v['L']==L and v['boundary']==bc=='P' and v['coords']==[[x,y]for x in range(L)for y in range(L)]
 def edge(steps):return sorted([*sorted((x*L+y,((x+dx)%L)*L+(y+dy)%L)),1]for x in range(L)for y in range(L)for dx,dy in steps)
 nn=edge(((1,0),(0,1)));nnn=edge(((1,1),(1,-1)));assert v['nn']==nn and v['nnn']==nnn and len(set(map(tuple,nn)))==len(set(map(tuple,nnn)))==2*N
 def site(p,u,w):return ((p+u+w)%L)*L+(u-w)%L
 q=[[p,u,w,site(p,u,w)]for p in range(2)for u in range(L)for w in range(L//2)]
 assert v['proof']['embedding']['quotient']==q and sorted(z[3]for z in q)==list(range(N))
 fold=[]
 for p,u,w,i in q:
  for du,dw in ((1,0),(0,1)):
   un,wn=u+du,w+dw
   if wn==L//2:un+=L//2;wn=0
   fold.append([*sorted((i,site(p,un%L,wn))),1])
 assert sorted(fold)==nnn
 blocks=[];U=L//4*4;V=(L//2)//4*4;W=L//2//2*2
 for p in range(2):
  blocks.extend(sorted(site(p,x,y)for x in range(i,i+4)for y in range(j,j+4))for i in range(0,U,4)for j in range(0,V,4))
  blocks.extend(sorted(site(p,x,y)for x in range(i,i+2)for y in range(j,j+2))for i in range(0,L,2)for j in range(0,W,2)if i>=U or j>=V)
  if W<L//2:blocks.extend(sorted((site(p,i,W),site(p,i+1,W)))for i in range(0,L,2))
 assert sorted(v['blocks'])==sorted(blocks) and sorted(x for b in blocks for x in b)==list(range(N))
 blocks=v['blocks']
 ix={x:i for i,b in enumerate(blocks)for x in b};classes=[[x,y,k,ix[x],ix[y]]for k,edges in [('NN',nn),('NNN',nnn)]for x,y,_ in edges];assert v['edge_classes']==classes
 cc=[[0,0]for _ in blocks]
 for x,y,k,i,j in classes:
  if i==j:cc[i][k=='NNN']+=1
 assert cc==v['proof']['block_census'] and all(cc[i]==[0,{16:24,4:4,2:1}[len(b)]]for i,b in enumerate(blocks))
 assert v['proof']['embedding']['means']==[[0,0,0]]*N and v['proof']['donor_dependency']==d
 local(v['proof']['local_plaquette']);local(v['proof']['local_singlet'])
 assert dict(v['proof']['local_plaquette']['amplitudes'])=={3:-1,5:2,6:-1,9:-1,10:2,12:-1} and dict(v['proof']['local_singlet']['amplitudes'])=={1:1,2:-1}
 big=sum(len(x)==16 for x in blocks);small=sum(len(x)==4 for x in blocks);di=sum(len(x)==2 for x in blocks);assert (v['proof']['big'],v['proof']['small'],v['proof']['dimers'])==(big,small,di)
 E=J2*(16*big*B4-2*small-F(3,4)*di)/N;assert F(v['upper_physical'])==E and F(v['upper_total'])==4*N*E and F(v['active_lower'])<=E<0 and F(v['raw_lower'])==4*N*F(v['active_lower']) and v['factor']==4*N
 floor=-13*J2/24 if J2>=1 else None;assert (F(v['class_floor']) if v['class_floor'] is not None else None)==floor and v['class_exclusion']==(floor is not None and E<floor) and v['thermal_sufficient']is None
 print('full',L,bc,J2,len(nn),len(nnn),len(blocks),'proof valid')
for i,z in enumerate(b['records']):
 v=z['row'];L=14;bc='P';raw=z['main'].encode();assert raw==z['pin'].encode()==(P/f'SYNTH-{i}-main.json').read_bytes()==(P/f'SYNTH-{i}-pin.json').read_bytes() and len(raw)==z['source_bytes']==81920 and h(raw)==z['source_sha'] and git(raw)==z['source_git'] and len((json.dumps(v,sort_keys=True,separators=(',',':'))+'\n').encode())==g['pilots'][i]['bytes']
 row(v,L,bc)
Q=2*(6*max(x['proof_ns']for x in g['pilots'])+12*max(x['ingress_ns']for x in g['pilots'])+6*max(x['writer_ns']for x in g['pilots']))+10**10
e=max(n['observed_exit_epoch_ns']-a['start_ns'],n['observed_exit_monotonic_ns']-a['start_mono_ns']);assert Q==g['qualification_ns']==rr['qualification_ns'] and 0<g['elapsed_ns']<=e==rr['elapsed_ns']<60*10**9 and e+Q<120*10**9
proj=sum((P/k).stat().st_size for k in set(s)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr','GENERIC-PILOT.json'})+6*max(x['bytes']for x in g['pilots'])+65536;assert proj==g['projected_bytes']<14<<20
print('PASS all38 controls/subchecks',sum(len(x['subchecks'])for x in b['control_evidence']),'Q',Q,'elapsed',e,'projection',proj,'final',H(P/'GENERIC-FINAL.sha256'),'native',H(R/'GENERIC-NATIVE.json'),'root',H(P/'GENERIC-root-receipt.json'),'actor',H(R/'GENERIC-ACTOR-OBSERVED.json'))

assert H(D/'GENERIC-DIRECT-NATIVE.json')=='b81a1091be1d6b9e9f1b678955a5231df05cfe073a1e507bf6e2e44c0d2bfc7a'

a2=J(P/'AUTH-TARGET.json');n2=J(R/'TARGET-NATIVE.json');rr2=J(R/'TARGET-root-receipt.json');t2=J(D/'TARGET-DIRECT-NATIVE.json');actor2=J(R/'TARGET-ACTOR-OBSERVED.json');z=J(P/'TARGET.json')
assert H(D/'TARGET-DIRECT-NATIVE.json')=='ad948741bf9c72f68b016f15355d74c7a49a68f351d4cf279a2db74f5f4e6f20'
assert all(a2[k]==a[k]==n2[k]==rr2[k]==t2['clock'][k]for k in clk) and a2['status']=='AUTHORIZED-TARGET-ONCE' and all(a2[k]==a[k]for k in ('audit','claim_commit','claim_git','lane','cpu','checker_sha','ownership_sha','review_sha'))
assert a2['generic_final_sha']==H(P/'GENERIC-FINAL.sha256') and a2['generic_review_sha']==H(P/'GENERIC-REVIEW.md')=='e6312716f409ca6791aa5cf01664857b4629b285b529ec36a15788b8755b44fd' and a2['generic_root_receipt_sha']==H(P/'GENERIC-root-receipt.json')
assert n2['native_exit']==t2['exit_code']==actor2['exit_code']==0 and all(x['status']=='PASS' for x in(n2,rr2,t2,actor2,z)) and all(x['guard_stop']is None and x['remaining_processes']==[]for x in(n2,t2,actor2))
assert t['observed_exit_epoch_ns']<t2['launch_epoch_ns']<=n2['launch_epoch_ns']<=n2['observed_exit_epoch_ns']<=t2['observed_exit_epoch_ns']<a['hard_ns'] and t['observed_exit_monotonic_ns']<t2['launch_mono_ns']<=n2['launch_mono_ns']<=n2['observed_exit_monotonic_ns']<=t2['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert min(a['hard_ns']-n2['launch_epoch_ns'],a['hard_mono_ns']-n2['launch_mono_ns'])>Q and n['native_cpu_s']+n2['native_cpu_s']<120
assert 0<n2['wait4_HWM']<=n2['aggregate_HWM']<128<<20 and 0<n2['peak_AS']<=128<<20 and 0<n2['peak_RSS']<128<<20 and 0<n2['peak_scratch']<16<<20 and n2['samples']>0 and n2['proc_samples']>0
assert 0<t2['wait4_HWM_bytes']+t2['root_parent_HWM_bytes']<128<<20 and 0<t2['peak_AS_bytes']<=128<<20 and 0<t2['peak_RSS_bytes']<128<<20 and 0<t2['peak_owned_bytes']<14<<20 and t2['samples']>0
assert n2['auth_sha']==rr2['authorization_sha']==H(P/'AUTH-TARGET.json') and n2['prelock_sha']==a2['prelock_sha']==H(P/'PRELOCK-TARGET.sha256') and n2['stderr_sha']==H(P/'TARGET.stderr') and n2['stdout_sha']==H(P/'TARGET.stdout') and (P/'TARGET.stderr').read_bytes()==b'' and n2['monitor_sha']==rr2['monitor_sha']==H(R/'TARGET-MONITOR.jsonl')
assert rr2['native_sha']==H(R/'TARGET-NATIVE.json') and rr2['result_sha']==H(P/'TARGET.json') and rr2['final_sha']==H(P/'TARGET-FINAL.sha256') and actor2['disposition_sha']==t2['disposition_sha']==H(R/'TARGET-DISPOSITION.json') and actor2['controller_sha']==t2['controller_sha']
assert t2['monitor_sha']==H(D/'TARGET-MONITOR.jsonl') and t2['stdout_sha']==H(D/'TARGET.stdout') and t2['stderr_sha']==H(D/'TARGET.stderr')
rs=J(P/'ROSTER.json')['rows'];ls={x['instance']:x for x in csv.DictReader((P/'CURRENT-LOWER.csv').open())};up=(P/'CURRENT-UPPER.md').read_text()
assert len(rs)==len(z['rows'])==z['qualified_count']==6 and z['audit']==a['audit'] and z['claim_commit']==a['claim_commit'] and z['lane']=='B' and z['phase']=='target'
for i,(r,y) in enumerate(zip(rs,z['rows'])):
 f=P/f'ROW-{i}.json';v=J(f);raw=(P/f'SOURCE-{i}-main.json').read_bytes();o=json.loads(raw)
 assert raw==(P/f'SOURCE-{i}-pin.json').read_bytes() and len(raw)==r['source_bytes'] and git(raw)==r['source_git']==v['source_git'] and h(raw)==v['source_sha'] and r['main_pin_exact'] is True
 assert {k:o[k]for k in r['metadata']}==r['metadata'] and o['model']=='J1J2' and o['lattice']=='square' and F(str(o['params']['J2']))==F(v['J2']) and r['id']==v['id']==o['instance_id']==y['id'] and v['id'] not in up and o['n_sites']==v['N'] and o['boundary']==v['boundary']=='P' and v['L']==10 and v['N']==100
 l=ls[v['id']];assert all(l[k]==x for k,x in r['lower'].items()) and F(l['physical_lower_exact'])==F(v['active_lower']) and F(l['storage_total_lower_exact'])==F(v['raw_lower']) and int(l['storage_per_physical_factor'])==v['factor']
 assert y=={'id':v['id'],'bytes':f.stat().st_size,'row_sha':H(f),**{k:v[k]for k in ('upper_total','upper_physical','status','class_exclusion','thermal_sufficient')}} and v['status']=='PASS' and not v['class_exclusion']
 row(v,v['L'],v['boundary'])
print('TARGET PASS 6 no class, final',H(P/'TARGET-FINAL.sha256'),'native',H(R/'TARGET-NATIVE.json'),'root',H(R/'TARGET-root-receipt.json'),'actor',H(R/'TARGET-ACTOR-OBSERVED.json'),'direct',H(D/'TARGET-DIRECT-NATIVE.json'),'elapsed',max(t2['observed_exit_epoch_ns']-a['start_ns'],t2['observed_exit_monotonic_ns']-a['start_mono_ns']))
