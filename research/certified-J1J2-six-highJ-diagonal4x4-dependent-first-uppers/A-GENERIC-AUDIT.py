import json,pathlib,hashlib,tarfile,io,math
from fractions import Fraction as F
from decimal import Decimal
D=pathlib.Path('/tmp/J1J2-six-highJ-diagonal4x4-dependent-upper-LaneA-actual-20270102'); R=pathlib.Path('/tmp/J1J2-six-highJ-diagonal4x4-dependent-upper-root-native-20270102/A'); P=pathlib.Path('/tmp/J1J2-six-highJ-diagonal4x4-dependent-upper-A-parent-direct-20270102')
H=lambda b:hashlib.sha256(b).hexdigest()
GH=lambda b:hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()
J=lambda p:json.loads(p.read_bytes())
C=lambda x:(json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=True)+'\n').encode()
def mani(p):
 a={}
 for l in p.read_text().splitlines():
  h,n=l.split('  ');assert n not in a and H((D/n).read_bytes())==h;a[n]=h
 return a
mf=mani(D/'GENERIC-FINAL.sha256'); pre=mani(D/'PRELOCK-GENERIC.sha256')
assert len(mf)==45 and len(pre)==37 and set(pre)<=set(mf)
g=J(D/'GENERIC.json'); x=J(D/'GENERIC-PILOT.json'); a=J(D/'AUTH-GENERIC.json'); n=J(R/'GENERIC-NATIVE.json'); rt=J(D/'GENERIC-root-receipt.json'); p=J(P/'GENERIC-DIRECT-NATIVE.json')
assert H((P/'GENERIC-DIRECT-NATIVE.json').read_bytes())=='59bdc96125f82a99efd5cf244d66e1dad0653be6016f48b93ab4ade1805d268f'
assert g['status']==x['status']==rt['status']==n['status']==p['status']=='PASS'
assert n['native_exit']==rt['exit_code']==p['exit_code']==0 and all(y['guard_stop'] is None for y in (n,rt,p)) and n['remaining_processes']==p['remaining_processes']==[]
assert rt['native_sha']==H((R/'GENERIC-NATIVE.json').read_bytes()) and rt['result_sha']==H((D/'GENERIC.json').read_bytes()) and g['pilot_sha']==H((D/'GENERIC-PILOT.json').read_bytes())
assert rt['authorization_sha']==H((D/'AUTH-GENERIC.json').read_bytes())==n['auth_sha'] and rt['prelock_sha']==H((D/'PRELOCK-GENERIC.sha256').read_bytes())==n['prelock_sha']
assert p['disposition_sha']==H((R/'GENERIC-DISPOSITION.json').read_bytes()) and p['controller_sha']==H(pathlib.Path('/tmp/J1J2-six-highJ-diagonal4x4-dependent-upper-root-controller-active-v3.py').read_bytes())
for k in ('start_ns','hard_ns','start_mono_ns','hard_mono_ns'):assert a[k]==n[k]==rt[k]==p['clock'][k]
for k,l in [('start_ns','hard_ns'),('start_mono_ns','hard_mono_ns')]:assert a[l]-a[k]==120*10**9
assert a['start_ns']<=n['launch_epoch_ns']<n['observed_exit_epoch_ns']<=p['observed_exit_epoch_ns']<a['hard_ns']
assert a['start_mono_ns']<=n['launch_mono_ns']<n['observed_exit_monotonic_ns']<=p['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert n['native_cpu_s']>0 and p['native_cpu_s']>0 and max(n['peak_AS'],n['aggregate_HWM'],n['peak_RSS'],p['peak_AS_bytes'],p['peak_RSS_bytes'],p['wait4_HWM_bytes']+p['root_parent_HWM_bytes'])<128*2**20 and max(n['peak_scratch'],p['peak_owned_bytes'])<14*2**20 and n['samples']>0 and p['samples']>0
spec=J(D/'CONTROLS.json');assert len(spec)==len(x['control_evidence'])==38 and g['controls']==[z['name'] for z in spec]
for i,(c,e) in enumerate(zip(spec,x['control_evidence'])):
 assert e['name']==c['name'] and e['status']=='PASS' and e['expected']==e['actual']==c['expected'] and e['subchecks'] and any(z['reason']==c['expected'] for z in e['subchecks'])
 assert all(z['reason']==('ACCEPT' if z['status']=='ACCEPT' else c['expected']) and z['status'] in ('ACCEPT','REJECT') for z in e['subchecks'])
 assert len({z['name'] for z in e['subchecks']})==len(e['subchecks'])
d=x['donor_dependency'];raw=(D/'DONOR-INDEPENDENT.tar.gz').read_bytes();assert H(raw)==d['archive_sha']
with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz') as t:
 m={z.name:t.extractfile(z).read() for z in t if z.isfile()}
assert len(m)==9 and H(m['SHA256SUMS'])==d['manifest_sha'] and {k:H(v) for k,v in m.items() if k!='SHA256SUMS'}==d['members']
assert F(d['pauli_numerator'],4*d['norm']*16)==F(d['B4']) and all(H((D/k).read_bytes())==v for k,v in d['source_packet'].items())
for i,z in enumerate(x['records']):
 r=z['row'];L=14;N=196;assert z['index']==i and r['N']==N and r['L']==L and r['boundary']=='P'
 b=z['main'].encode();assert b==z['pin'].encode()==(D/f'SYNTH-{i}-main.json').read_bytes()==(D/f'SYNTH-{i}-pin.json').read_bytes() and len(b)==81920==z['source_bytes'] and H(b)==r['source_sha']==z['source_sha'] and GH(b)==r['source_git']==z['source_git']
 s=json.loads(b,parse_float=Decimal);j=F(s['params']['J2']);assert j==(F(17,20),F(5,4))[i]==F(r['J2'])
 coords=[[u,v] for u in range(L) for v in range(L)];assert r['coords']==coords
 nn=[];dd=[]
 for a0,(u,v) in enumerate(coords):
  for b0 in range(a0+1,N):
   x0,y0=coords[b0];du,dv=(x0-u)%L,(y0-v)%L
   if (du==0 and dv in (1,L-1)) or (dv==0 and du in (1,L-1)):nn.append([a0,b0,1])
   if du in (1,L-1) and dv in (1,L-1):dd.append([a0,b0,1])
 assert nn==r['nn'] and dd==r['nnn'] and len(nn)==len(dd)==392
 qp=lambda p,u,v:((p+u+v)%L)*L+(u-v)%L
 assert r['proof']['embedding']['quotient']==[[p,u,v,qp(p,u,v)] for p in range(2) for u in range(L) for v in range(7)]
 blocks=[]
 for p0 in range(2):
  for u in (0,4,8):blocks.append(sorted(qp(p0,u+a,b) for a in range(4) for b in range(4)))
  for v in (0,2):blocks.append(sorted(qp(p0,12+a,v+b) for a in range(2) for b in range(2)))
  for u in range(0,14,2):blocks.append(sorted(qp(p0,u+a,4+b) for a in range(2) for b in range(2)))
  for u in range(0,14,2):blocks.append(sorted(qp(p0,u+a,6) for a in range(2)))
 assert r['blocks']==blocks and sorted(sum(blocks,[]))==list(range(N))
 loc={k:b for b,ss in enumerate(blocks) for k in ss};assert r['edge_classes']==[[u,v,k,loc[u],loc[v]] for k,ee in [('NN',nn),('NNN',dd)] for u,v,w in ee]
 census=[[len(ss),sum(loc[u]==loc[v]==i for u,v,w in nn),sum(loc[u]==loc[v]==i for u,v,w in dd)] for i,ss in enumerate(blocks)]
 assert census==r['proof']['block_census'] and all(x[1]==0 and x[2]=={16:24,4:4,2:1}[x[0]] for x in census)
 for name,Nloc in [('local_plaquette',4),('local_singlet',2)]:
  z0=r['proof'][name];v=dict(z0['amplitudes']);norm=sum(a*a for a in v.values());assert norm==z0['norm']
  assert all(sum(a*v.get(m^(1<<k),0) for m,a in v.items())==sum(a*a*(1 if m>>k&1 else -1) for m,a in v.items())==0 for k in range(Nloc))
  for k,l,ev in z0['pair_pauli']:
   q=sum(a*(a if (m>>k&1)==(m>>l&1) else -a+2*v.get(m^(1<<k)^(1<<l),0)) for m,a in v.items())
   assert F(q,norm)==F(ev)
 E=j*(6*16*F(d['B4'])-18*2-14*F(3,4))
 assert F(r['proof']['physical_total'])==E and F(r['upper_physical'])==E/N and F(r['upper_total'])==4*E and F(r['active_lower'])<=E/N and F(r['raw_lower'])==4*N*F(r['active_lower'])
 assert r['class_floor']==(None if j<1 else str(-13*j/24)) and r['class_exclusion']==(j>=1 and E/N<-13*j/24)
 assert g['pilots'][i]['bytes']==len(C(r))
print('all synthetic exact proof and native custody passed',len(mf),len(pre),g['qualification_ns'],g['projected_bytes'])
print('timing',g['pilots'],g['elapsed_ns'])
print('controls subchecks',sum(len(e['subchecks']) for e in x['control_evidence']))

assert g['qualification_ns']==2*(6*max(z['proof_ns'] for z in g['pilots'])+12*max(z['ingress_ns'] for z in g['pilots'])+6*max(z['writer_ns'] for z in g['pilots']))+10**10
assert g['projected_bytes']<14*2**20 and 0<g['elapsed_ns']<60*10**9
