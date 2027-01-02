import json,hashlib,pathlib as P
T=P.Path('/tmp');stem='Hchain10-continuum-compact-dilation';S=T/(stem+'-LaneA-actual-20270102');R=T/(stem+'-root-native-20270102')/'A';D=T/(stem+'-A-parent-direct-20270102');X=T/(stem+'-source-activation-20270102')
def H(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def J(p):return json.loads(p.read_bytes())
m={k:v for v,k in (l.split('  ')for l in (S/'PRELOCK-GENERIC.sha256').read_text().splitlines())}
assert len(m)==49 and all(H(S/k)==v for k,v in m.items())
assert set(x.name for x in S.iterdir())==set(m)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr'}
a=J(S/'AUTH-GENERIC.json');r=J(R/'GENERIC-NATIVE.json');d=J(D/'GENERIC-DIRECT-NATIVE.json');disp=J(R/'GENERIC-DISPOSITION.json')
assert H(D/'GENERIC-DIRECT-NATIVE.json')=='d849d95ac1754e4d8bd321b8b7315060b2db1420841c72a7b0f6450aacdbf77a'
assert r['native_exit']==1 and r['status']=='NONWIN' and r['guard_stop']=='NATIVE'and r['remaining_processes']==[] and d['exit_code']==1 and d['status']=='NONWIN' and d['guard_stop']is None and d['remaining_processes']==[] and d['disposition_sha']is None
assert r['auth_sha']==H(S/'AUTH-GENERIC.json') and r['prelock_sha']==H(S/'PRELOCK-GENERIC.sha256') and r['stdout_sha']==H(S/'GENERIC.stdout')and r['stderr_sha']==H(S/'GENERIC.stderr') and r['monitor_sha']==H(R/'GENERIC-MONITOR.jsonl')
assert d['stdout_sha']==H(D/'GENERIC.stdout') and d['stderr_sha']==H(D/'GENERIC.stderr') and d['monitor_sha']==H(D/'GENERIC-MONITOR.jsonl')
assert d['controller_sha']==H(T/(stem+'-root-controller-active-v2.py')) and d['release_sha']==H(X/'RELEASE-A.json') and a['checker_sha']==H(S/'checker.py')==H(X/'A-active.py')
for k in ('start_ns','start_mono_ns','hard_ns','hard_mono_ns'):assert a[k]==r[k]==d['clock'][k]==J(R/'CLOCK.json')[k]
assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==60*10**9 and a['start_ns']<=r['launch_epoch_ns']<=r['observed_exit_epoch_ns']<=d['observed_exit_epoch_ns']<a['hard_ns'] and a['start_mono_ns']<=r['launch_mono_ns']<=r['observed_exit_monotonic_ns']<=d['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert r['samples']==r['proc_samples']==4 and d['samples']==11 and r['peak_AS']<128<<20 and d['peak_AS_bytes']<128<<20 and d['peak_owned_bytes']<14<<20 and r['aggregate_HWM']<128<<20 and d['wait4_HWM_bytes']+d['root_parent_HWM_bytes']<128<<20
assert not (S/'GENERIC.stdout').read_bytes()and not (D/'GENERIC.stdout').read_bytes()
assert 'ValueError: inherited limits' in (S/'GENERIC.stderr').read_text() and 'ValueError: generic native exact roles' in (D/'GENERIC.stderr').read_text() and disp=={'status':'NONWIN','no_target':True,'reason':"ValueError('generic native exact roles')"}
assert not any(x.name.startswith(('TARGET','AUTH-TARGET','PRELOCK-TARGET','ROW-','GENERIC-FINAL','GENERIC-PILOT','GENERIC.json')) for x in S.iterdir()) and not (R/'GENERIC-ACTOR-OBSERVED.json').exists()
print('A terminal exact pre-generic inherited limits rejection; no target or proof artifacts;',len(m)+4,'stage roles; original dual 60s; native',H(R/'GENERIC-NATIVE.json'),'outer',H(D/'GENERIC-DIRECT-NATIVE.json'))
