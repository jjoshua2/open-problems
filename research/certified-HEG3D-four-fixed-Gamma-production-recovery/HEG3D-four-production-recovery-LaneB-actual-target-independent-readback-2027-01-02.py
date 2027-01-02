import json,hashlib,re,math,itertools
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
import mpmath as mp
mp.mp.dps=135
h=lambda b:hashlib.sha256(b).hexdigest()
git=lambda b:hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
canon=lambda x:(json.dumps(x,sort_keys=True,separators=(',',':'))+'\n').encode()
J=lambda p:json.loads(p.read_bytes())
mpf=lambda x:mp.mpf(F(x).numerator)/F(x).denominator
def checkint(x,iv):
 assert len(iv)==2 and mpf(iv[0])<=x<=mpf(iv[1]),(x,iv)
def norm(v):return sum(i*i for i in v)
def modes(l,n):
 return sorted((v for v in itertools.product(range(-8,9),repeat=3) if (l=='sc' or v[0]%2==v[1]%2==v[2]%2)),key=lambda v:(norm(v),v))[:n]
def hist(v):
 return Counter(norm(tuple(a-b for a,b in zip(x,y))) for x,y in itertools.combinations(v,2))
def energy(n,r,vol,M,H,xi):
 a=(4*mp.pi*n/(3*mpf(vol)))**(mp.mpf(1)/3)*mpf(r)
 return a,2*mp.pi**2*mpf(M)/a**2,-mpf(H)/(mp.pi*mpf(vol)*a),n*xi/(2*a)
import csv
base='/tmp/HEG3D-four-production-recovery';s=Path(base+'-LaneB-actual-20270102');r=Path(base+'-root-native-20270102/B');d=Path(base+'-parent-direct-20270102')
def raw(k):return (s/k).read_bytes()
def j(k):return J(s/k)
previous=j('GENERIC-PILOT.json');old=J(Path('/tmp/HEG3D-four-B-footer-development-LaneB-attempt1-20270102/CONTROL-RESULT.json'))
assert h(Path('/tmp/HEG3D-four-B-footer-development-LaneB-attempt1-20270102/CONTROL-RESULT.json').read_bytes())=='db9f6d5a1c57fe44d6cd4aa505b4fc1b5fc026bcac335609999e4297acd4d484'
for a,b in zip(previous['records'],old['records']):assert canon(a['row'])==canon(b['row'])
# All Ewald primitive terms independent of N,rs. Reuse exactly audited directed finite shell enclosures and tail.
generics={x['row']['lattice']:x['row']['proof'] for x in previous['records']}
low={v['instance']:v for v in csv.DictReader(raw('CURRENT-LOWER.csv').decode().splitlines())}
urows={x.split('|')[1].strip().strip(chr(96)).split()[0] for x in raw('CURRENT-UPPER.md').decode().splitlines() if x.startswith('|') and x.split('|')[1].strip()}
rr=j('ROSTER.json');t=j('TARGET.json');assert t['status']=='PASS' and t['qualified_count']==4 and len(rr)==len(t['rows'])==4
cnt=0
for i,ro in enumerate(rr):
 w=j(f'ROW-{i}.json');q=w['proof'];b=raw(f'SOURCE-{i}-main.json');pin=raw(f'SOURCE-{i}-pin.json');assert b==pin and (h(b),git(b),len(b))==(ro['sha'],ro['git'],ro['bytes']) and w['source_sha']==ro['sha'] and w['source_git']==ro['git']
 z=json.loads(b);N=ro['N'];lat=ro['lattice'];rs=ro['params']['rs'];assert z['model']=='HEG3D' and z['instance_id']==w['id']==ro['id'] and z['n_sites']==w['N']==N and z['lattice']==w['lattice']==lat and z['boundary']==w['boundary']=='P' and z['params']==ro['params'] and w['rs']==rs and w['N_up']==ro['params']['N_up'] and w['N_dn']==ro['params']['N_dn'] and w['twist']=='Gamma'
 assert ro['id'] not in urows and F(low[ro['id']]['physical_lower_exact'])==F(ro['lower'])==F(w['active_lower']) and F(low[ro['id']]['storage_total_lower_exact'])==F(ro['raw_lower'])==F(w['raw_lower'])==N*F(w['active_lower']) and int(low[ro['id']]['storage_per_physical_factor'])==w['factor']==N
 gp=generics[lat];keys=('precision_grid','pi','primitive','reciprocal','volume0','real_histogram','reciprocal_histogram','real_shells','reciprocal_shells','large_scalar_interval','tail','real_sum','reciprocal_sum','point_self','background','xi_interval')
 assert all(q[k]==gp[k] for k in keys)
 up=modes(lat,w['N_up']);dn=modes(lat,w['N_dn']);assert q['occupations']=={'up':list(map(list,up)),'dn':list(map(list,dn))}
 histo=hist(up)+hist(dn);assert q['pair_histogram']==sorted([k,n] for k,n in histo.items()) and q['pair_count']==sum(histo.values())==len(up)*(len(up)-1)//2+len(dn)*(len(dn)-1)//2
 M=sum(map(norm,up+dn));H=sum((F(n,k) for k,n in histo.items()),F());assert M==int(q['M']) and H==F(q['H'])
 vol=F(q['volume0']);assert vol==(1 if lat=='sc' else F(1,4))
 # Independent rational enclosure checks of components from stored certified pi,xi and side.
 def I(k):return tuple(map(F,q[k]))
 def mul(a,b):v=[x*y for x in a for y in b];return min(v),max(v)
 def scale(a,b):return mul(a,(F(b),F(b)))
 def inv(a):assert a[0]*a[1]>0;return 1/a[1],1/a[0]
 def add(*x):return sum(v[0] for v in x),sum(v[1] for v in x)
 def contain(a,b):assert a[0]<=b[0]<=b[1]<=a[1],(a,b)
 pi=I('pi');xi=I('xi_interval');side=I('side_interval');rad=scale(pi,F(4*N,3*vol)*rs**3)
 assert side[0]>0 and side[0]**3<=rad[0]<=rad[1]<=side[1]**3
 k=scale(mul(mul(pi,pi),inv(mul(side,side))),2*M)
 e=scale(inv(mul(pi,side)),-H/vol)
 se=scale(mul(xi,inv(side)),F(N,2))
 # Independent interval propagation can be wider due repeated pi; recorded per-operation grid
 # can only be outward, verify enclosure of direct rational operands.
 contain(I('kinetic_interval'),k);contain(I('exchange_interval'),e);contain(I('self_interval'),se);assert I('hartree_interval')==(0,0)
 total=add(I('kinetic_interval'),I('exchange_interval'),I('self_interval'));contain(I('direct_interval'),total);contain(I('U_total_interval'),total)
 contain(I('dilation_interval'),add(k,e,se))
 assert I('U_physical_interval')==scale(I('U_total_interval'),F(1,N))
 uv=F(math.ceil(I('U_total_interval')[1]*10**10),10**10);assert F(w['upper_total'])==uv and F(w['upper_physical'])==uv/N and uv>=F(w['raw_lower']) and w['negative']==(uv<0) and w['lower_sanity'] and w['status']=='PASS'
 y=t['rows'][i];assert y==dict(id=w['id'],row_sha=h(raw(f'ROW-{i}.json')),bytes=len(raw(f'ROW-{i}.json')),status=w['status'],upper_physical=w['upper_physical'],upper_total=w['upper_total'],negative=w['negative'])
 cnt+=w['negative'];print(w['id'],'M',M,'pair_count',sum(histo.values()),'H',H,'upper',uv,'negative',w['negative'])
assert cnt==t['negative_count']
print('SCIENCE_PASS')

def hs(p):return h(p.read_bytes())
def manifest(p):
 rows=[x.split('  ',1) for x in p.read_text().splitlines()];m={k:v for v,k in rows};assert len(m)==len(rows);return m
pre=manifest(s/'PRELOCK-TARGET.sha256');fin=manifest(s/'TARGET-FINAL.sha256');gf=manifest(s/'GENERIC-FINAL.sha256')
assert len(pre)==63 and len(fin)==72 and len(gf)==60 and set(pre)==set(gf)|{'GENERIC-FINAL.sha256','GENERIC-REVIEW.md','TARGET-ADMISSION.json'}
assert set(fin)==set(pre)|{'PRELOCK-TARGET.sha256','AUTH-TARGET.json','TARGET.stdout','TARGET.stderr','TARGET.json',*(f'ROW-{i}.json' for i in range(4))}
assert set(x.name for x in s.iterdir())==set(fin)|{'TARGET-FINAL.sha256'} and all(hs(s/k)==v for k,v in fin.items()) and all(fin[k]==v for k,v in pre.items()) and all(pre[k]==v for k,v in gf.items())
a=j('AUTH-TARGET.json');ga=j('AUTH-GENERIC.json');ad=j('TARGET-ADMISSION.json');g=j('GENERIC.json');n=J(r/'TARGET-NATIVE.json');rr=J(r/'TARGET-root-receipt.json');di=J(r/'TARGET-DISPOSITION.json');actor=J(r/'TARGET-ACTOR-OBSERVED.json');dr=d/'B-TARGET-DIRECT-NATIVE.json';b=J(dr);gr=j('GENERIC-root-receipt.json');gp=J(r/'GENERIC-REVIEW-PIN.json')
assert hs(dr)=='4e5c4f4539de2d4ad4eb6f901fb35a7c5e91eb928a7643aab8f07d3b57dc4aec'
X=Path(base+'-source-activation-20270102')
assert hs(X/'RELEASE.json')==b['release_sha']==actor['release_sha'] and hs(Path(base+'-root-controller-active-v1.py'))==b['actor_sha']==actor['controller_sha']
assert hs(X/'B-active.py')==pre['checker.py']==a['checker_sha']==ga['checker_sha'] and hs(X/'B-SOURCE-REVIEW.md')==pre['SOURCE-REVIEW.md']==a['review_sha']
assert a['claim_git']==git(raw('CLAIM.md')) and a['audit']==h(raw('POSTCLAIM-AUDIT.json')) and a['ownership_sha']==pre['OWNERSHIP.json'] and a['prelock_sha']==hs(s/'PRELOCK-TARGET.sha256') and a['target_admission_sha']==hs(s/'TARGET-ADMISSION.json')
assert a['status']=='AUTHORIZED-TARGET-ONCE' and a['lane']=='B' and a['cpu']==4 and a['generic_review_sha']==hs(s/'GENERIC-REVIEW.md')==gp['sha']=='0cc9c106c8b75f79749d50f4b05a8aa338b18333d29354d6bd77a89aa6664145' and a['generic_final_sha']==gp['final_sha']==hs(s/'GENERIC-FINAL.sha256')
assert gp['status']=='PASS' and gp['native_sha']==hs(r/'GENERIC-NATIVE.json')==gr['native_sha'] and gp['actor_sha']==hs(r/'GENERIC-ACTOR-OBSERVED.json') and gp['root_receipt_sha']==hs(s/'GENERIC-root-receipt.json')
assert ad['status']=='QUALIFIED-BOTH' and set(ad['generics'])=={'A','B'} and ad['lane']=='B' and ad['claim_commit']==a['claim_commit'] and ad['audit']==a['audit']
for suf in ('ns','mono_ns'):
 for lab in ('','combined_'):
  st=lab+'start_'+suf;ed=lab+'hard_'+suf
  assert a[st]==n[st]==rr[st]==b['clock'][st]==ad[st] and a[ed]==n[ed]==rr[ed]==b['clock'][ed]==ad[ed] and a[ed]-a[st]==(900 if lab else 180)*10**9
  if lab:assert a[st]==ga[st] and a[ed]==ga[ed]
bb=ad['generics']['B'];aa=ad['generics']['A'];assert bb['final_sha']==gp['final_sha'] and bb['review_sha']==gp['sha'] and bb['native_sha']==gp['native_sha'] and bb['root_receipt_sha']==gp['root_receipt_sha']
for v in (aa,bb):
 assert v['status']=='PASS' and all(re.fullmatch('[0-9a-f]{64}',v[k]) for k in ['final_sha','review_sha','native_sha','root_receipt_sha']) and v['hard_ns']-v['start_ns']==v['hard_mono_ns']-v['start_mono_ns']==90*10**9 and 0<v['elapsed_ns']<90*10**9 and 0<v['qualification_ns']<180*10**9
 assert v['start_ns']<=v['observed_exit_epoch_ns']<v['hard_ns'] and v['start_mono_ns']<=v['observed_exit_monotonic_ns']<v['hard_mono_ns'] and v['elapsed_ns']==max(v['observed_exit_epoch_ns']-v['start_ns'],v['observed_exit_monotonic_ns']-v['start_mono_ns'])
assert all(bb[k]==gr[k] for k in ['qualification_ns','elapsed_ns','start_ns','start_mono_ns','hard_ns','hard_mono_ns','observed_exit_epoch_ns','observed_exit_monotonic_ns'])
assert aa['start_ns']==a['combined_start_ns'] and aa['start_mono_ns']==a['combined_start_mono_ns'] and aa['observed_exit_epoch_ns']<bb['start_ns']<bb['observed_exit_epoch_ns']<a['start_ns'] and aa['observed_exit_monotonic_ns']<bb['start_mono_ns']<bb['observed_exit_monotonic_ns']<a['start_mono_ns']
opaque=ad['prior_target'];assert set(opaque)=={'status','final_sha','review_sha','native_sha','disposition_sha'} and opaque['status']=='PASS' and all(re.fullmatch('[0-9a-f]{64}',opaque[k]) for k in opaque if k!='status')
assert a['combined_hard_ns']-n['launch_epoch_ns']>=270*10**9 and a['combined_hard_mono_ns']-n['launch_mono_ns']>=270*10**9
assert a['hard_ns']-n['launch_epoch_ns']>g['qualification_ns'] and a['hard_mono_ns']-n['launch_mono_ns']>g['qualification_ns']
for q in (n,rr,b,actor):assert q['status']=='PASS' and q['claim_commit']==a['claim_commit']
assert rr['native_sha']==hs(r/'TARGET-NATIVE.json') and rr['result_sha']==hs(s/'TARGET.json') and n['auth_sha']==rr['authorization_sha']==hs(s/'AUTH-TARGET.json') and n['prelock_sha']==a['prelock_sha']
assert di==dict(status='PASS',native_sha=rr['native_sha'],final_sha=hs(s/'TARGET-FINAL.sha256'),review_required=True) and rr['final_sha']==di['final_sha'] and b['disposition_sha']==actor['disposition_sha']==hs(r/'TARGET-DISPOSITION.json')
assert n['native_exit']==b['exit_code']==actor['exit_code']==0 and n['guard_stop'] is b['guard_stop'] is actor['guard_stop'] is None and n['remaining_processes']==b['remaining_processes']==actor['remaining_processes']==[]
assert a['combined_start_ns']<=a['start_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<=b['observed_exit_epoch_ns']<min(a['hard_ns'],a['combined_hard_ns'])
assert a['combined_start_mono_ns']<=a['start_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_monotonic_ns']<=b['observed_exit_monotonic_ns']<min(a['hard_mono_ns'],a['combined_hard_mono_ns'])
assert hs(r/'TARGET-MONITOR.jsonl')==n['monitor_sha']==rr['monitor_sha'];ms=[json.loads(x) for x in (r/'TARGET-MONITOR.jsonl').read_text().splitlines()]
assert len(ms)==n['samples']==n['proc_samples']>0 and all(x['AS']==sum(y[3] for y in x['processes']) and x['RSS']==sum(y[4] for y in x['processes']) for x in ms)
for k,v,cap in [('AS','peak_AS',256*2**20),('RSS','peak_RSS',256*2**20),('owned_bytes','peak_scratch',32*2**20)]:assert max(x[k] for x in ms)<=n[v]<cap
assert n['aggregate_HWM']<256*2**20 and n['native_cpu_s']<180
assert hs(d/'B-TARGET-MONITOR.jsonl')==b['monitor_sha'];ms=[json.loads(x) for x in (d/'B-TARGET-MONITOR.jsonl').read_text().splitlines()]
assert len(ms)==b['samples']>0 and all(x['as_bytes']==sum(y[2] for y in x['tree']) and x['rss_bytes']==sum(y[3] for y in x['tree']) for x in ms)
for k,v,cap in [('as_bytes','peak_AS_bytes',256*2**20),('rss_bytes','peak_RSS_bytes',256*2**20),('owned_bytes','peak_owned_bytes',32*2**20)]:assert max(x[k] for x in ms)<=b[v]<cap
assert b['root_parent_HWM_bytes']+b['wait4_HWM_bytes']<256*2**20 and b['native_cpu_s']<180 and hs(d/'B-TARGET.stderr')==b['stderr_sha'] and hs(d/'B-TARGET.stdout')==b['stdout_sha'] and hs(s/'TARGET.stderr')==n['stderr_sha'] and hs(s/'TARGET.stdout')==n['stdout_sha']
assert all(x['bytes']<=131072 for x in t['rows']) and sum(x['bytes'] for x in t['rows'])<=4*131072 and len(raw('TARGET.json'))<=131072
print('CUSTODY_PASS',len(pre),len(fin),hs(s/'TARGET-FINAL.sha256'),rr['native_sha'],hs(dr),n['samples'],b['samples'])
