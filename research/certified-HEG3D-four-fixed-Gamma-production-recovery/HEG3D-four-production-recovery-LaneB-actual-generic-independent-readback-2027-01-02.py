import hashlib,json,pathlib,re
from fractions import Fraction as F
P=pathlib.Path
base='/tmp/HEG3D-four-production-recovery'
s=P(base+'-LaneB-actual-20270102');r=P(base+'-root-native-20270102/B');d=P(base+'-parent-direct-20270102');X=P(base+'-source-activation-20270102')
H=lambda b:hashlib.sha256(b).hexdigest()
G=lambda b:hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
C=lambda x:(json.dumps(x,sort_keys=True,separators=(',',':'))+'\n').encode()
def J(p):return json.loads(p.read_bytes())
def hs(p):return H(p.read_bytes())
def m(p):
 rows=[x.split('  ',1) for x in p.read_text().splitlines()]; q={k:h for h,k in rows}; assert len(q)==len(rows);return q
pre=m(s/'PRELOCK-GENERIC.sha256');final=m(s/'GENERIC-FINAL.sha256');common=m(P(base+'-common-manifest.sha256'))
assert len(pre)==51 and len(final)==60 and len(common)==48 and set(final)==set(pre)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr','GENERIC.json','GENERIC-PILOT.json','GENERIC-WRITER-PROXY.bin','GENERIC-monitor.json','GENERIC-root-receipt.json'}
assert set(x.name for x in s.iterdir())==set(final)|{'GENERIC-FINAL.sha256'} and all(hs(s/k)==h for k,h in final.items()) and all(pre[k]==final[k] for k in pre) and all(pre[k]==h for k,h in common.items())
a=J(s/'AUTH-GENERIC.json');o=J(s/'OWNERSHIP.json');g=J(s/'GENERIC.json');p=J(s/'GENERIC-PILOT.json');n=J(r/'GENERIC-NATIVE.json');rr=J(s/'GENERIC-root-receipt.json');di=J(r/'GENERIC-DISPOSITION.json');actor=J(r/'GENERIC-ACTOR-OBSERVED.json');dr=d/'B-GENERIC-DIRECT-NATIVE.json';b=J(dr)
assert hs(dr)=='e9752af2b5b78949f02352611088e2cccf704c583f2a70f9f6ef7d5a3029e7ec'
assert hs(X/'RELEASE.json')==b['release_sha']==actor['release_sha'] and hs(P(base+'-root-controller-active-v1.py'))==b['actor_sha']==actor['controller_sha']
assert hs(X/'B-active.py')==pre['checker.py']==a['checker_sha'] and hs(X/'B-SOURCE-REVIEW.md')==pre['SOURCE-REVIEW.md']==a['review_sha']
assert a['claim_git']==G((s/'CLAIM.md').read_bytes()) and a['audit']==hs(s/'POSTCLAIM-AUDIT.json') and a['ownership_sha']==pre['OWNERSHIP.json'] and a['prelock_sha']==hs(s/'PRELOCK-GENERIC.sha256')
assert all(a[k]==o[k] for k in ['claim_commit','claim_git','lane','cpu']) and a['status']=='AUTHORIZED-GENERIC-ONLY' and a['lane']=='B'
for q in (g,n,rr,b,actor):assert q['status']=='PASS' and q['claim_commit']==a['claim_commit']
assert rr['native_sha']==hs(r/'GENERIC-NATIVE.json') and rr['result_sha']==hs(s/'GENERIC.json') and n['auth_sha']==rr['authorization_sha']==hs(s/'AUTH-GENERIC.json') and n['prelock_sha']==rr['prelock_sha']==a['prelock_sha']
assert di==dict(status='PASS',native_sha=rr['native_sha'],final_sha=hs(s/'GENERIC-FINAL.sha256')) and b['disposition_sha']==actor['disposition_sha']==hs(r/'GENERIC-DISPOSITION.json')
assert n['native_exit']==rr['exit_code']==b['exit_code']==actor['exit_code']==0 and n['guard_stop'] is rr['guard_stop'] is b['guard_stop'] is actor['guard_stop'] is None and n['remaining_processes']==b['remaining_processes']==actor['remaining_processes']==[]
for suf in ('ns','mono_ns'):
 for lab in ('','combined_'):
  st=lab+'start_'+suf;ed=lab+'hard_'+suf
  assert a[st]==n[st]==rr[st]==b['clock'][st] and a[ed]==n[ed]==rr[ed]==b['clock'][ed] and a[ed]-a[st]==(900 if lab else 90)*10**9
assert a['combined_start_ns']<=a['start_ns']<=n['launch_epoch_ns']<=n['observed_exit_epoch_ns']<=b['observed_exit_epoch_ns']<a['hard_ns']<a['combined_hard_ns']
assert a['combined_start_mono_ns']<=a['start_mono_ns']<=n['launch_mono_ns']<=n['observed_exit_monotonic_ns']<=b['observed_exit_monotonic_ns']<a['hard_mono_ns']<a['combined_hard_mono_ns']
assert rr['elapsed_ns']==max(n['observed_exit_epoch_ns']-a['start_ns'],n['observed_exit_monotonic_ns']-a['start_mono_ns'])
assert hs(r/'GENERIC-MONITOR.jsonl')==n['monitor_sha']==hs(s/'GENERIC-monitor.json');ms=[json.loads(x) for x in (r/'GENERIC-MONITOR.jsonl').read_text().splitlines()]
assert len(ms)==n['samples']==n['proc_samples']>0 and all(x['AS']==sum(y[3] for y in x['processes']) and x['RSS']==sum(y[4] for y in x['processes']) for x in ms)
for k,v,cap in [('AS','peak_AS',256*2**20),('RSS','peak_RSS',256*2**20),('owned_bytes','peak_scratch',32*2**20)]:assert max(x[k] for x in ms)<=n[v]<cap
assert n['aggregate_HWM']<256*2**20 and n['native_cpu_s']<90
assert hs(d/'B-GENERIC-MONITOR.jsonl')==b['monitor_sha'];ms=[json.loads(x) for x in (d/'B-GENERIC-MONITOR.jsonl').read_text().splitlines()]
assert len(ms)==b['samples']>0 and all(x['as_bytes']==sum(y[2] for y in x['tree']) and x['rss_bytes']==sum(y[3] for y in x['tree']) for x in ms)
for k,v,cap in [('as_bytes','peak_AS_bytes',256*2**20),('rss_bytes','peak_RSS_bytes',256*2**20),('owned_bytes','peak_owned_bytes',32*2**20)]:assert max(x[k] for x in ms)<=b[v]<cap
assert b['root_parent_HWM_bytes']+b['wait4_HWM_bytes']<256*2**20 and b['native_cpu_s']<90 and hs(d/'B-GENERIC.stderr')==b['stderr_sha'] and hs(d/'B-GENERIC.stdout')==b['stdout_sha'] and hs(s/'GENERIC.stderr')==n['stderr_sha'] and hs(s/'GENERIC.stdout')==n['stdout_sha']
old=P('/tmp/HEG3D-four-B-footer-development-LaneB-attempt1-20270102');oldresult=old/'CONTROL-RESULT.json';assert hs(oldresult)=='db9f6d5a1c57fe44d6cd4aa505b4fc1b5fc026bcac335609999e4297acd4d484';prev=J(oldresult)
for k,v in J(s/'CALIBRATION-PINS.json')['roles'].items():
 z=(s/k).read_bytes();assert (len(z),H(z),G(z))==(v['bytes'],v['sha256'],v['git']) and z==(old/k).read_bytes()
# Every scientific raw proof byte equals the separately independent audited actual engineering row,
# including full 62/106 controls, calibrated signed moments and all directed Ewald terms.
assert p['status']==g['status']=='PASS' and p['lane']=='B' and p['phase']=='generic' and len(p['records'])==2
assert hs(s/'GENERIC-PILOT.json')==g['pilot_sha'] and len((s/'GENERIC-PILOT.json').read_bytes())==g['pilot_bytes']
for i,(rec,pr) in enumerate(zip(p['records'],prev['records'])):
 w=rec['row'];lat=w['lattice'];raw=(s/f'GAMMA-SYNTH-{lat.upper()}-main.json').read_bytes()
 assert rec['index']==i and raw==(s/f'GAMMA-SYNTH-{lat.upper()}-pin.json').read_bytes()==rec['main'].encode()==rec['pin'].encode() and len(raw)==rec['source_bytes']==pr['source_bytes'] and H(raw)==pr['source_sha']==w['source_sha'] and G(raw)==w['source_git']
 assert C(w)==C(pr['row']) and H(C(w))==pr['row_sha'] and len(C(w))==pr['row_bytes']==g['pilots'][i]['bytes']
 q=w['proof'];assert w['N']==240 and w['N_up']==w['N_dn']==120 and q['pair_count']==14280
 print('EXACT_IDENTICAL',lat,H(C(w)),len(C(w)),len(q['real_shells']),len(q['reciprocal_shells']))
cs=p['records'][0]['row']['proof']['generic_control_records'];cr=J(s/'CONTROLS.json')['controls'];assert len(cs)==len(cr)==62 and g['controls']==[x['name'] for x in cs]
for x,y in zip(cs,cr):
 assert x['name']==y['name'] and x['status']=='PASS' and y['expected'] in {z['reason'] for z in x['subchecks']} and all(z['status']==('ACCEPT' if z['reason']=='ACCEPT' else 'REJECT') and z['reason'] in ('ACCEPT',y['expected']) for z in x['subchecks'])
assert sum(len(x['subchecks']) for x in cs)==106
print('CONTROLS',len(cs),sum(len(x['subchecks']) for x in cs))
w=g['writer_proxy'];prox=(s/'GENERIC-WRITER-PROXY.bin').read_bytes();prefix=b'HEG3D FOUR GAMMA GENERIC WRITER CAPACITY PROXY ONLY; NOT A PHYSICAL PROOF\n';assert prox==prefix+b'X'*(131072-len(prefix)) and len(prox)==w['bytes']==g['row_cap']==131072 and H(prox)==w['sha'] and w['writer_ns']>0
ps=g['pilots'];assert [q['index'] for q in ps]==[0,1] and all(type(q[k]) is int and q[k]>0 for q in ps for k in ['proof_ns','ingress_ns','writer_ns','bytes'])
Q=2*(4*max(q['proof_ns'] for q in ps)+8*max(q['ingress_ns'] for q in ps)+4*max(w['writer_ns'],*(q['writer_ns'] for q in ps)))+15*10**9
assert Q==rr['qualification_ns']==g['qualification_ns']<180*10**9 and 0<g['elapsed_ns']<90*10**9
size=sum((s/k).stat().st_size for k in set(pre)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr','GENERIC-PILOT.json','GENERIC-WRITER-PROXY.bin'})
assert g['projected_bytes']==size+6*131072<28*2**20
print('PASS',len(pre),len(final),hs(s/'GENERIC-FINAL.sha256'),'Q',Q,'projected',g['projected_bytes'],'native',rr['native_sha'],'actor',hs(dr),'samples',n['samples'],b['samples'])
