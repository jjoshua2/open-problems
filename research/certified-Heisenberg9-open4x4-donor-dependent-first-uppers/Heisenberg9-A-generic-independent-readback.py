import pathlib,json,hashlib,tarfile,io,collections
from fractions import Fraction as F
S=pathlib.Path('/tmp/Heisenberg9-open4x4-donor-dependent-upper-LaneA-actual-20270102')
R=pathlib.Path('/tmp/Heisenberg9-open4x4-donor-dependent-upper-root-native-20270102/A')
D=pathlib.Path('/tmp/Heisenberg9-open4x4-donor-dependent-upper-A-parent-direct-20270102')
def h(b):return hashlib.sha256(b).hexdigest()
def H(p):return h(p.read_bytes())
def j(p):return json.loads(p.read_bytes())
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def mf(p):
 d={}
 for line in p.read_text().splitlines():
  h0,n=line.split('  ');assert n not in d and H(S/n)==h0;d[n]=h0
 return d
m=mf(S/'GENERIC-FINAL.sha256');pre=mf(S/'PRELOCK-GENERIC.sha256')
assert set(m)|{'GENERIC-FINAL.sha256'}=={p.name for p in S.iterdir()} and len(m)==len(pre)+8 and all(m[k]==v for k,v in pre.items())
g=j(S/'GENERIC.json');p=j(S/'GENERIC-PILOT.json');rr=j(S/'GENERIC-root-receipt.json');a=j(S/'AUTH-GENERIC.json');n=j(R/'GENERIC-NATIVE.json');o=j(D/'GENERIC-DIRECT-NATIVE.json')
assert H(D/'GENERIC-DIRECT-NATIVE.json')=='d342b80e3eb06f225d43563d669cb259792a4b48af984f5153b18bf1e5511d81'
assert H(R/'GENERIC-NATIVE.json')==rr['native_sha'] and n['auth_sha']==rr['authorization_sha']==H(S/'AUTH-GENERIC.json') and n['prelock_sha']==rr['prelock_sha']==H(S/'PRELOCK-GENERIC.sha256')
assert rr['result_sha']==H(S/'GENERIC.json') and g['pilot_sha']==H(S/'GENERIC-PILOT.json') and g['pilot_bytes']==(S/'GENERIC-PILOT.json').stat().st_size
assert g['status']==p['status']==rr['status']==n['status']==o['status']=='PASS' and type(n['native_exit'])is int and n['native_exit']==0 and type(o['exit_code'])is int and o['exit_code']==0 and n['guard_stop'] is o['guard_stop'] is None and not n['remaining_processes'] and not o['remaining_processes']
for k in ('start_ns','hard_ns','start_mono_ns','hard_mono_ns'):assert a[k]==rr[k]==n[k]==o['clock'][k]
assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==180*10**9
assert a['start_ns']<n['launch_epoch_ns']<n['observed_exit_epoch_ns']<o['observed_exit_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<n['launch_mono_ns']<n['observed_exit_monotonic_ns']<o['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert rr['elapsed_ns']==max(n['observed_exit_epoch_ns']-a['start_ns'],n['observed_exit_monotonic_ns']-a['start_mono_ns']) and rr['elapsed_ns']<90*10**9
assert max(o['peak_AS_bytes'],o['peak_RSS_bytes'],o['wait4_HWM_bytes']+o['root_parent_HWM_bytes'],n['aggregate_HWM'],n['peak_AS'],n['peak_RSS'])<128<<20 and max(o['peak_owned_bytes'],n['peak_scratch'])<16<<20 and o['samples']>0 and n['samples']>0
for k,path in [('monitor_sha','GENERIC-MONITOR.jsonl'),('stdout_sha','GENERIC.stdout'),('stderr_sha','GENERIC.stderr')]:assert o[k]==H(D/path)
assert n['monitor_sha']==H(R/'GENERIC-MONITOR.jsonl') and n['stdout_sha']==H(S/'GENERIC.stdout') and n['stderr_sha']==H(S/'GENERIC.stderr')
spec=j(S/'CONTROLS.json');assert len(spec)==len(p['control_evidence'])==36 and [x['name'] for x in spec]==g['controls']
for x,y in zip(spec,p['control_evidence']):
 assert x['name']==y['name'] and x['expected']==y['actual']==y['expected'] and y['status']=='PASS' and y['subchecks']
dep=p['donor_dependency'];assert H(S/'DONOR-INDEPENDENT.tar.gz')==dep['archive_sha'] and all(H(S/k)==v for k,v in dep['source_packet'].items())
with tarfile.open(S/'DONOR-INDEPENDENT.tar.gz') as t:
 seen={}
 for z in t:
  if z.isdir():continue
  k=z.name.removeprefix('./');assert z.isfile() and k not in seen and '..' not in k.split('/');seen[k]=h(t.extractfile(z).read())
assert all(seen[k]==v for k,v in dep['members'].items()) and len(dep['members'])==8
B=F(dep['pauli_numerator'],dep['norm']*4*16);assert B==F(dep['B4']) and dep['symmetry']=={'Mz':'0','complement_even':True,'real':True,'zero_means':True}
for i,rec in enumerate(p['records']):
 row=rec['row'];pr=row['proof'];L=56;N=L*L;boundary=['O','P'][i];assert rec['boundary']==row['boundary']==boundary and row['N']==N and row['L']==L
 a0=(S/f'SYNTH-{i}-main.json').read_bytes();b0=(S/f'SYNTH-{i}-pin.json').read_bytes();assert a0==b0==rec['main'].encode()==rec['pin'].encode() and h(a0)==row['source_sha']==rec['source_sha'] and git(a0)==row['source_git']==rec['source_git']
 coords=[[x,y] for x in range(L) for y in range(L)];assert row['coords']==coords
 edges=set()
 for x,y in coords:
  for dx,dy in ((1,0),(0,1)):
   xx,yy=x+dx,y+dy
   if boundary=='P':xx%=L;yy%=L
   if xx<L and yy<L:edges.add(tuple(sorted((x*L+y,xx*L+yy))))
 assert row['nn']==[list(e)+[1] for e in sorted(edges)] and not row['nnn']
 blocks=[[x*L+y for x in range(i0,i0+4) for y in range(j0,j0+4)] for i0 in range(0,L,4) for j0 in range(0,L,4)]
 assert row['blocks']==blocks
 tag={s:k for k,v in enumerate(blocks) for s in v};assert len(tag)==N
 cls=[[u,v,'NN',tag[u],tag[v]] for u,v in sorted(edges)];assert cls==row['edge_classes']
 count=collections.Counter(tag[u] for u,v in edges if tag[u]==tag[v]);assert all(count[k]==24 for k in range(len(blocks))) and pr['block_census']==[[16,24,0]]*196
 for k in ('local_plaquette','local_singlet'):
  z=pr[k];amp=dict(z['amplitudes']);norm=sum(x*x for x in amp.values());assert norm==z['norm'] and all(mask.bit_count()==z['n']//2 for mask in amp)
  for site in range(z['n']):assert sum(v*v*(1 if mask>>site&1 else -1) for mask,v in amp.items())==0
  for u,v,pauli in z['pair_pauli']:
   val=0
   for mask,c in amp.items():
    unequal=((mask>>u)^(mask>>v))&1;val+=c*c*(-1 if unequal else 1)
    if unequal:val+=2*c*amp.get(mask^(1<<u)^(1<<v),0)
   assert F(val,norm)==F(pauli)
 assert pr['big']==196 and pr['small']==pr['dimers']==0 and pr['embedding']['all_cross_means_zero'] is True and pr['donor_dependency']==dep
 assert F(pr['physical_total'])==N*B and F(row['upper_physical'])==B and F(row['upper_total'])==4*N*B and row['factor']==4*N and F(row['raw_lower'])==4*N*F(row['active_lower']) and F(row['active_lower'])<=B
 assert F(row['class_floor'])==F(-13,24) and row['class_exclusion']==(B<F(-13,24)) and F(row['thermal_sufficient'])==F(10,7)*(F(-13,24)-B)
 raw=(json.dumps(row,sort_keys=True,separators=(',',':'))+'\n').encode();assert len(raw)==g['pilots'][i]['bytes']
 print(boundary,'edges',len(edges),'blocks',len(blocks),'row_bytes',len(raw))
P=max(x['proof_ns'] for x in g['pilots']);I=max(x['ingress_ns'] for x in g['pilots']);W=max(x['writer_ns'] for x in g['pilots']);q=2*(9*P+18*I+9*W)+10**10
assert q==g['qualification_ns']==rr['qualification_ns'] and rr['elapsed_ns']+q<180*10**9 and g['projected_bytes']<14<<20 and sum((S/k).stat().st_size for k in m)+9*max(x['bytes'] for x in g['pilots'])+65536<14<<20
print('PASS',len(pre),len(m),'Q',q,'GFINAL',H(S/'GENERIC-FINAL.sha256'),'outer',H(D/'GENERIC-DIRECT-NATIVE.json'))
