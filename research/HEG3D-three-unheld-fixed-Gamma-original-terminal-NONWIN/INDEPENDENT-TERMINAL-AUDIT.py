import pathlib,hashlib,json,stat
P=pathlib.Path
S=P('/tmp/HEG3D-three-unheld-fixed-Gamma-LaneA-actual-20270102');R=P('/tmp/HEG3D-three-unheld-fixed-Gamma-root-native-20270102/A');D=P('/tmp/HEG3D-three-unheld-fixed-Gamma-parent-direct-20270102');X=P('/tmp/HEG3D-three-unheld-fixed-Gamma-source-activation-20270102')
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
J=lambda p:json.loads(p.read_bytes())
def mani(p):
 z={}
 for line in p.read_text().splitlines():
  h,k=line.split('  ');assert k not in z and P(k).name==k and H(S/k)==h;z[k]=h
 return z
pre=mani(S/'PRELOCK-GENERIC.sha256');co=mani(P('/tmp/HEG3D-three-unheld-fixed-Gamma-common-source-20270102-manifest.sha256'));assert len(pre)==49 and len(co)==46 and all(pre[k]==v for k,v in co.items())
assert set(x.name for x in S.iterdir())==set(pre)|{'PRELOCK-GENERIC.sha256','AUTH-GENERIC.json','GENERIC.stdout','GENERIC.stderr'} and len(list(S.iterdir()))==53 and all(stat.S_ISREG(p.lstat().st_mode) and p.lstat().st_nlink==1 for p in S.iterdir())
assert set(p.name for p in R.iterdir())=={'GENERIC-FAILURE.json','GENERIC-MONITOR.jsonl','GENERIC-NATIVE.json'}
a=J(S/'AUTH-GENERIC.json');n=J(R/'GENERIC-NATIVE.json');d=J(D/'A-GENERIC-DIRECT-NATIVE.json');f=J(R/'GENERIC-FAILURE.json')
assert a['claim_commit']==n['claim_commit']==d['claim_commit']=='01c14d341756cbca43ac1fcfdedcd5c120e0d991' and a['audit']==n['audit']=='bdf3189a6d19a4ea35bf0b5808cbd2647fca9c8fa6034e29af12abac988f288a' and a['lane']==n['lane']=='A' and a['status']=='AUTHORIZED-GENERIC-ONLY'
assert a['checker_sha']==pre['checker.py']=='2d0f4c9ea19d9fbaa15cfa819eaa32757247c68fe7a165f440a497d9ef66dae0' and a['ownership_sha']==pre['OWNERSHIP.json'] and a['review_sha']==pre['SOURCE-REVIEW.md'] and a['prelock_sha']==n['prelock_sha']==H(S/'PRELOCK-GENERIC.sha256') and n['auth_sha']==H(S/'AUTH-GENERIC.json')
assert n['native_exit']==d['exit_code']==1 and n['status']==d['status']==f['status']=='NONWIN' and n['guard_stop']=='NATIVE' and d['guard_stop'] is None and n['remaining_processes']==d['remaining_processes']==[] and f==dict(lane='A',no_retry=True,phase='generic',reason="ValueError('generic native exact roles')",status='NONWIN')
assert H(D/'A-GENERIC-DIRECT-NATIVE.json')=='d852d2d39bf8970c893db3824f0ebdba54d039b93eb73c4724e325d2f59eb058'
assert n['stderr_sha']==H(S/'GENERIC.stderr') and n['stdout_sha']==H(S/'GENERIC.stdout') and n['monitor_sha']==H(R/'GENERIC-MONITOR.jsonl') and d['stderr_sha']==H(D/'A-GENERIC.stderr') and d['stdout_sha']==H(D/'A-GENERIC.stdout') and d['monitor_sha']==H(D/'A-GENERIC-MONITOR.jsonl')
for k in ('start_ns','start_mono_ns','hard_ns','hard_mono_ns','combined_start_ns','combined_start_mono_ns','combined_hard_ns','combined_hard_mono_ns'):assert n[k]==a[k]
assert a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==90*10**9 and a['combined_hard_ns']-a['combined_start_ns']==a['combined_hard_mono_ns']-a['combined_start_mono_ns']==900*10**9
assert d['launch_epoch_ns']<=a['start_ns']<=n['launch_epoch_ns']<n['observed_exit_epoch_ns']<=d['observed_exit_epoch_ns']<a['hard_ns'] and d['launch_mono_ns']<=a['start_mono_ns']<=n['launch_mono_ns']<n['observed_exit_monotonic_ns']<=d['observed_exit_monotonic_ns']<a['hard_mono_ns']
assert 0<n['native_cpu_s']<=d['native_cpu_s']<90 and max(n['peak_AS'],n['peak_RSS'],n['aggregate_HWM'],d['peak_AS_bytes'],d['peak_RSS_bytes'],d['wait4_HWM_bytes']+d['root_parent_HWM_bytes'])<256<<20 and max(n['peak_scratch'],d['peak_owned_bytes'])<28<<20
ns=[json.loads(x)for x in (R/'GENERIC-MONITOR.jsonl').read_text().splitlines()];ds=[json.loads(x)for x in (D/'A-GENERIC-MONITOR.jsonl').read_text().splitlines()]
assert len(ns)==n['samples']==n['proc_samples']==6 and len(ds)==d['samples']==21 and all(0<x['AS']<=n['peak_AS'] and 0<x['RSS']<=n['peak_RSS'] and x['owned_bytes']<=n['peak_scratch'] for x in ns)and all(0<x['as_bytes']<=d['peak_AS_bytes'] and 0<x['rss_bytes']<=d['peak_RSS_bytes'] and x['owned_bytes']<=d['peak_owned_bytes']for x in ds)
assert not (S/'GENERIC.json').exists()and not (S/'GENERIC-PILOT.json').exists()and not (S/'GENERIC-WRITER-PROXY.bin').exists()and not (S/'AUTH-TARGET.json').exists()and not (P('/tmp/HEG3D-three-unheld-fixed-Gamma-LaneB-actual-20270102')/'AUTH-GENERIC.json').exists()
src=(S/'checker.py').read_text().splitlines();assert "synthetic_marker" in src[94] and "SOURCE_KEYS" in src[94] and "details,cal=controls()" in src[449]
assert (S/'GENERIC.stderr').read_text().endswith('ValueError: SOURCE_KEYS\n') and (D/'A-GENERIC.stderr').read_text().endswith('ValueError: generic native exact roles\n')
for tag,c,h0 in [('SC','X','4591e41dbac3a0151f61e70a0e612c2e087f8ec9cb770cd7fa676be449a2959f'),('FCC','Y','57ac86a926e2efc5e451bf21069859aa9fa2f2abec3e9dc7febf38af9ad66361')]:
 p=S/f'GAMMA-SYNTH-{tag}-main.json';assert p.read_bytes()==(S/f'GAMMA-SYNTH-{tag}-pin.json').read_bytes() and H(p)==h0 and J(p)['rows']==[{'padding':c*33000}]
 print(tag,'exact source rows padding-only, mismatched asserted marker',h0)
print('PASS independent terminal metadata NONWIN',len(pre)+4,H(R/'GENERIC-NATIVE.json'),H(D/'A-GENERIC-DIRECT-NATIVE.json'),H(R/'GENERIC-FAILURE.json'),len(ns),len(ds))
