# Read-only independent actual Hchain10 synthetic guard evidence audit.
# Run only after root gives actual outer receipt SHA and external exit0.
import hashlib,json,sys,stat,os
from pathlib import Path as P
T=P('/tmp');X=T/'Hchain10-guard-qualification-source-activation-20270102';S=T/'Hchain10-guard-qualification-synthetic-20270102';R=T/'Hchain10-guard-qualification-root-native-20270102';D=T/'Hchain10-guard-qualification-parent-direct-20270102'
CAP=30*10**9;AS=128<<20;SCR=16<<20;EVID=14<<20
CLAIM='d2c423ea04ba21eba4d67453fc2703576d11b55e';SCOPE='Hchain10-synthetic-inherited-guard-engineering'
RELEASE='fc92b98cdc3ca533d924acf81c7a095057657999dbc4603521a9633b20d40c4b'
OBS='05aa94c19bf71e9c2ffeaab74fafe4d6c362383d3c4cef132e2e222e2558b8f9';CHILD='cec9ec04c3363729fceccec348770f2c7df183fdab8d95e3c8e9bef135bae132'
PARENT=T/'Hchain10-guard-qualification-direct-parent-active-v1.py';PARSHA='ff990636aabbac7708e9f2bb3e2b8113f903905a78cf021512e1919c5fc7f7e2'
PY=P('/opt/codex/runtimes/codex-primary-runtime/dependencies/python/bin/python3.12');PYSHA='ffa91f4fb142089dcfe1b2b874ce8641ef1a6f55c2505b8a81ca687ed7b8e796'
CK=('start_ns','start_mono_ns','hard_ns','hard_mono_ns')
cases=('EXACT_POSITIVE','CORE_HARD_MISMATCH','AS_MISMATCH','FSIZE_MISMATCH','CPU_MISMATCH','AFFINITY_EXPECTATION_MISMATCH','ROLE_EXTRA','ROLE_HASH')
reasons=('ACCEPT','CORE','AS','FSIZE','CPU','AFFINITY','ROLE_EXTRA','ROLE_HASH')
h=lambda b:hashlib.sha256(b).hexdigest()
C=lambda x:(json.dumps(x,sort_keys=True,separators=(',',':'))+'\n').encode()
def read(p):
 st=p.lstat();assert stat.S_ISREG(st.st_mode)and st.st_nlink==1 and st.st_uid==os.getuid();b=p.read_bytes();en=p.lstat();assert (st.st_ino,st.st_dev,st.st_size,st.st_mtime_ns)==(en.st_ino,en.st_dev,en.st_size,en.st_mtime_ns) and len(b)==st.st_size;return b
H=lambda p:h(read(p))
def unique(xs):
 d={}
 for k,v in xs:assert k not in d;d[k]=v
 return d
def J(p):
 b=read(p);x=json.loads(b,object_pairs_hook=unique);assert C(x)==b;return x
def names(p,s):assert {q.name for q in p.iterdir()}==set(s)
def mf(p):
 d={}
 for line in read(p).decode().splitlines():
  a,k=line.split('  ');assert k not in d;d[k]=a
 assert read(p)==''.join(d[k]+'  '+k+'\n'for k in sorted(d)).encode();return d
def clock(z):
 assert set(z)==set(CK)and all(type(v)is int and v>0 for v in z.values()) and z['hard_ns']-z['start_ns']==z['hard_mono_ns']-z['start_mono_ns']==CAP
def lim(raw):
 out={}
 for k,n in [('CORE','Max core file size'),('AS','Max address space'),('FSIZE','Max file size'),('CPU','Max cpu time')]:
  l=next(x for x in raw.splitlines()if x.startswith(n+' '));out[k]=[-1 if s=='unlimited'else int(s)for s in l[len(n):].split()[:2]]
 return out
def status(raw):
 d={k:v.strip()for k,v in (l.split(':',1)for l in raw.splitlines()if ':'in l)}
 return int(d['Pid']),d['Cpus_allowed_list']
def limits(i):
 d={'CORE':[0,0],'AS':[AS,AS],'FSIZE':[SCR,SCR],'CPU':[60,60]}
 if i==1:d['CORE']=[0,4096]
 if i==2:d['AS']=[96<<20]*2
 if i==3:d['FSIZE']=[15<<20]*2
 if i==4:d['CPU']=[59,59]
 return d
def monitor(p):
 raw=read(p);rows=[json.loads(l,object_pairs_hook=unique)for l in raw.splitlines()];assert raw==b''.join(C(v)for v in rows) and len(rows)>0;return rows
assert len(sys.argv)==2 and H(D/'DIRECT-NATIVE.json')==sys.argv[1]
rel=J(X/'RELEASE.json');assert H(X/'RELEASE.json')==RELEASE and rel['claim_commit']==CLAIM and rel['scope']==SCOPE and rel['interpreter_sha']==PYSHA;names(X,set(rel['roles'])|{'RELEASE.json'});assert all(H(X/k)==v for k,v in rel['roles'].items()) and rel['roles']['observer.py']==OBS and rel['roles']['child.py']==CHILD and H(PARENT)==PARSHA and h(PY.read_bytes())==PYSHA
names(D,('PREFLIGHT.json','OBSERVER.stdout','OBSERVER.stderr','MONITOR.jsonl','DIRECT-NATIVE.json'))
out=J(D/'DIRECT-NATIVE.json');pf=J(D/'PREFLIGHT.json');oc=out['clock'];clock(oc);assert pf['clock']==oc and out['claim_commit']==pf['claim_commit']==CLAIM and out['scope']==pf['scope']==SCOPE and out['release_sha']==pf['release_sha']==RELEASE and out['observer_sha']==OBS and out['parent_sha']==pf['parent_sha']==PARSHA and out['preflight_sha']==H(D/'PREFLIGHT.json')
assert pf['actual']['CORE']==[0,pf['inherited']['CORE'][1]] and (pf['actual']['CORE'][1]==-1 or pf['actual']['CORE'][1]>=4096) and pf['actual']['AS']==[AS]*2 and pf['actual']['FSIZE']==[SCR]*2 and pf['actual']['CPU']==[60,60] and pf['affinity']==[4] and lim(pf['raw_limits'])==pf['actual']
assert out['status']=='NONWIN' and type(out['native_exit'])is int and out['native_exit']==1 and out['guard_stop']=="RuntimeError('OUTER_NATIVE')" and out['remaining_processes']==out['cleanup_errors']==[] and 0<out['native_cpu_s']<60 and 0<out['wait4_HWM']+out['parent_HWM']<AS
assert out['argv']==[str(PY),'-I','-B',str(X/'observer.py'),'--release-sha',RELEASE]
assert oc['start_ns']<=out['launch_epoch_ns']<=out['observed_exit_epoch_ns']<oc['hard_ns'] and oc['start_mono_ns']<=out['launch_mono_ns']<=out['observed_exit_monotonic_ns']<oc['hard_mono_ns']
assert out['stdout_sha']==H(D/'OBSERVER.stdout') and out['stderr_sha']==H(D/'OBSERVER.stderr') and read(D/'OBSERVER.stdout')==b'' and b'StopIteration' in read(D/'OBSERVER.stderr') and out['monitor_sha']==H(D/'MONITOR.jsonl')
m=monitor(D/'MONITOR.jsonl');assert len(m)==out['samples'] and max(x['AS']for x in m)==out['peak_AS'] and max(x['RSS']for x in m)==out['peak_RSS'] and max(x['owned']for x in m)==out['peak_owned']
for v in m:
 assert len(v['tree'])>1 and len({x[0]for x in v['tree']})==len(v['tree']) and any(x[:2]==[out['pid'],out['birth']]and x[2]>0 and x[3]>0 for x in v['tree'])
 assert v['AS']==sum(x[2]for x in v['tree']) and v['RSS']==sum(x[3]for x in v['tree']) and 0<v['AS']<=AS and 0<v['RSS']<AS and 0<v['owned']<EVID and out['launch_epoch_ns']<=v['epoch_ns']<out['observed_exit_epoch_ns'] and out['launch_mono_ns']<=v['mono_ns']<out['observed_exit_monotonic_ns']
names(S,[f'{i+1:02d}-{k}'for i,k in enumerate(cases[:3])]);names(R,['HOST-PRE-ADMISSION.json','HOST-QUALIFIED.json','ENGINEERING-RESULT.json']+[f'{i+1:02d}-{k}'for i,k in enumerate(cases[:3])])
g=J(R/'ENGINEERING-RESULT.json');hp=J(R/'HOST-PRE-ADMISSION.json');hq=J(R/'HOST-QUALIFIED.json');c=g['clock'];clock(c)
assert g['scope']==hp.get('scope',SCOPE)==SCOPE and g['claim_commit']==CLAIM and g['status']=='NONWIN' and g['reason']=='StopIteration()' and g['no_target'] is True and g['remaining_processes']==g['cleanup_errors']==[] and out['result_sha'] is None and hp['clock']==c and hp['release_sha']==RELEASE and hq['status']=='PASS' and hp['limits']==hq['inherited']==hq['observed']==pf['actual'] and hq['affinity']==[4] and lim(hq['inherited_proc'])==lim(hq['observed_proc'])==lim(hp['raw_limits'])==hq['observed']
assert out['launch_epoch_ns']<=c['start_ns']<=out['observed_exit_epoch_ns']<c['hard_ns'] and out['launch_mono_ns']<=c['start_mono_ns']<=out['observed_exit_monotonic_ns']<c['hard_mono_ns']
meta=json.loads(read(X/'FIXTURES.json'),object_pairs_hook=unique);assert [tuple(x)for x in meta['cases']]==[(k,reasons[i],0 if i==0 else 2)for i,k in enumerate(cases)]
prevw=c['start_ns'];prevm=c['start_mono_ns']
for i,k in enumerate(cases[:2]):
 s=S/f'{i+1:02d}-{k}';r=R/s.name;reason=reasons[i];rc=0 if i==0 else 2
 names(r,('stdout','stderr','PREEXEC.json','POSTEXEC.json','TERMINAL.json','MONITOR.jsonl','NATIVE.json'))
 n=J(r/'NATIVE.json');assert n['final_sha']==H(s/'FINAL.sha256')
 assert n['status']=='PASS'and n['case']==k and n['reason']==reason and type(n['native_exit'])is int and n['native_exit']==n['expected_exit']==rc and n['remaining_processes']==[] and n['samples']>=2 and 0<n['native_cpu_s']<60 and 0<n['wait4_HWM']+n['observer_HWM']<AS
 assert prevw<=n['launch_epoch_ns']<=n['exit_epoch_ns']<=out['observed_exit_epoch_ns'] and prevm<=n['launch_mono_ns']<=n['exit_mono_ns']<=out['observed_exit_monotonic_ns'];prevw=n['exit_epoch_ns'];prevm=n['exit_mono_ns']
 assert n['exit_epoch_ns']<c['hard_ns'] and n['exit_mono_ns']<c['hard_mono_ns']
 for f,key in [('PREEXEC.json','preexec_sha'),('POSTEXEC.json','postexec_sha'),('TERMINAL.json','terminal_sha'),('MONITOR.jsonl','monitor_sha'),('stdout','stdout_sha'),('stderr','stderr_sha')]:assert H(r/f)==n[key]
 assert read(r/'stdout')==read(r/'stderr')==b''
 pre=J(r/'PREEXEC.json');post=J(r/'POSTEXEC.json');term=J(r/'TERMINAL.json');a=pre['observed'];b=post['external'];ch=post['child']['observed'];want=limits(i)
 assert bytes.fromhex(pre['marker_hex'])==b'GUARD-PREEXEC-v1\n' and a['phase']=='PREEXEC_STOPPED' and a['state']=='T' and b['phase']=='POSTEXEC_LIVE' and b['state'] not in ('T','Z') and post['child']['stage']=='POSTEXEC' and post['child']['case']==k
 assert all(v['pid']==n['pid'] and v['birth']==n['birth'] and v['limits']==want for v in (a,b,ch)) and lim(a['raw_limits'])==lim(b['raw_limits'])==want and status(a['raw_status'])==status(b['raw_status'])==(n['pid'],'4') and ch['affinity']==[4] and a['affinity']==b['affinity']=='4'
 assert b['exe']==ch['executable']==ch['sys_executable']==str(PY) and b['exe_sha']==ch['exe_sha']==PYSHA and b['exe_dev']==ch['exe_dev']==PY.stat().st_dev and b['exe_inode']==ch['exe_inode']==PY.stat().st_ino and ch['flags']=={'isolated':1,'dont_write_bytecode':1}
 auth=J(s/'AUTH.json');ar=mf(s/'PRELOCK.sha256');static={'DATA-A.bin','DATA-B.bin','checker.py','SOURCE-REVIEW.md','OWNERSHIP.json'};assert set(ar)==static and all(H(s/f)==v for f,v in ar.items()if (i,f)!=(7,'DATA-B.bin'))
 assert auth==dict(status='AUTHORIZED-SYNTHETIC-ONLY',scope=SCOPE,claim_commit=CLAIM,case=k,prelock_sha=H(s/'PRELOCK.sha256'),checker_sha=CHILD,review_sha=rel['roles']['CHILD-REVIEW.md'],ownership_sha=H(s/'OWNERSHIP.json'),**c)
 assert J(s/'OWNERSHIP.json')==dict(scope=SCOPE,claim_commit=CLAIM,case=k,cpu=4,checker_sha=CHILD,review_sha=rel['roles']['CHILD-REVIEW.md'])
 av=[str(PY),'-I','-B','checker.py',k,H(s/'AUTH.json'),H(s/'PRELOCK.sha256')];assert ch['argv']==av[3:] and bytes.fromhex(b['cmdline_hex'])==b'\0'.join(x.encode()for x in av)+b'\0'
 assert ar['checker.py']==CHILD and ar['SOURCE-REVIEW.md']==rel['roles']['CHILD-REVIEW.md']
 for f,v in meta['data'].items():
  raw=v['raw'].encode('ascii');assert len(raw)==v['bytes'] and h(raw)==v['sha']==ar[f]
  assert read(s/f)==(raw[:-1]+b'C'if (i,f)==(7,'DATA-B.bin')else raw)
 entry=static|{'PRELOCK.sha256','AUTH.json'}
 if i==6:entry.add('EXTRA.txt');assert read(s/'EXTRA.txt')==meta['extra_raw'].encode('ascii')
 if i==0:
  entry.add('RESULT.json');assert J(s/'RESULT.json')==dict(status='PASS',case=k,data_a_sha=ar['DATA-A.bin'],data_b_sha=ar['DATA-B.bin'],source_sha=CHILD,claim_commit=CLAIM)
 assert term==dict(stage='TERMINAL',case=k,status='PASS'if i==0 else'REJECT',reason=reason,result_sha=H(s/'RESULT.json')if i==0 else None)
 names(s,entry|{'FINAL.sha256'});fm=mf(s/'FINAL.sha256');assert set(fm)==entry and all(H(s/f)==v for f,v in fm.items()) and H(s/'FINAL.sha256')==n['final_sha']
 a2=monitor(r/'MONITOR.jsonl');assert len(a2)==n['samples'] and max(v['AS']for v in a2)==n['peak_AS'] and max(v['RSS']for v in a2)==n['peak_RSS'] and max(v['owned_bytes']for v in a2)==n['peak_owned']
 for v in a2:
  assert v['pid']==n['pid'] and v['birth']==n['birth'] and 0<v['AS']<=AS and 0<v['RSS']<AS and 0<v['owned_bytes']<EVID and n['launch_epoch_ns']<=v['epoch_ns']<=n['exit_epoch_ns'] and n['launch_mono_ns']<=v['mono_ns']<=n['exit_mono_ns']
 print(k,reason,rc,'full actual independently verified',H(r/'NATIVE.json'),n['final_sha'])

# Case 3 is incomplete. Only actual preserved files, never recreate missing terminal/final.
i=2;k=cases[i];s=S/f'{i+1:02d}-{k}';r=R/s.name
names(r,('stdout','stderr','PREEXEC.json','POSTEXEC.json','NONWIN.json','MONITOR.jsonl'))
names(s,('DATA-A.bin','DATA-B.bin','checker.py','SOURCE-REVIEW.md','OWNERSHIP.json','AUTH.json','PRELOCK.sha256'))
n=J(r/'NONWIN.json');assert n['status']=='NONWIN'and n['case']==k and n['reason']=='StopIteration()'and type(n['native_exit'])is int and n['native_exit']==2 and n['remaining_processes']==n['cleanup_errors']==[] and 0<n['wait4_HWM']<AS
assert n['stdout_sha']==H(r/'stdout') and n['stderr_sha']==H(r/'stderr') and read(r/'stdout')==read(r/'stderr')==b''
pre=J(r/'PREEXEC.json');post=J(r/'POSTEXEC.json');a=pre['observed'];b=post['external'];ch=post['child']['observed'];want=limits(i)
assert bytes.fromhex(pre['marker_hex'])==b'GUARD-PREEXEC-v1\n' and a['phase']=='PREEXEC_STOPPED' and a['state']=='T' and b['phase']=='POSTEXEC_LIVE' and b['state'] not in ('T','Z') and post['child']['stage']=='POSTEXEC' and post['child']['case']==k
assert all(v['pid']==n['pid']and v['birth']==n['birth']and v['limits']==want for v in (a,b,ch)) and lim(a['raw_limits'])==lim(b['raw_limits'])==want and status(a['raw_status'])==status(b['raw_status'])==(n['pid'],'4') and ch['affinity']==[4]
assert b['exe']==ch['executable']==ch['sys_executable']==str(PY) and b['exe_sha']==ch['exe_sha']==PYSHA and b['exe_dev']==ch['exe_dev']==PY.stat().st_dev and b['exe_inode']==ch['exe_inode']==PY.stat().st_ino and ch['flags']=={'isolated':1,'dont_write_bytecode':1}
auth=J(s/'AUTH.json');ar=mf(s/'PRELOCK.sha256');assert set(ar)=={'DATA-A.bin','DATA-B.bin','checker.py','SOURCE-REVIEW.md','OWNERSHIP.json'} and all(H(s/f)==v for f,v in ar.items())
assert auth==dict(status='AUTHORIZED-SYNTHETIC-ONLY',scope=SCOPE,claim_commit=CLAIM,case=k,prelock_sha=H(s/'PRELOCK.sha256'),checker_sha=CHILD,review_sha=rel['roles']['CHILD-REVIEW.md'],ownership_sha=H(s/'OWNERSHIP.json'),**c)
assert J(s/'OWNERSHIP.json')==dict(scope=SCOPE,claim_commit=CLAIM,case=k,cpu=4,checker_sha=CHILD,review_sha=rel['roles']['CHILD-REVIEW.md'])
av=[str(PY),'-I','-B','checker.py',k,H(s/'AUTH.json'),H(s/'PRELOCK.sha256')];assert ch['argv']==av[3:] and bytes.fromhex(b['cmdline_hex'])==b'\0'.join(x.encode()for x in av)+b'\0'
for f,v in meta['data'].items():assert read(s/f)==v['raw'].encode('ascii')and H(s/f)==v['sha']==ar[f]
m3=monitor(r/'MONITOR.jsonl');assert len(m3)==n['samples']
for v in m3:
 assert v['pid']==n['pid']and v['birth']==n['birth'] and 0<v['AS']<=AS and 0<v['RSS']<AS and 0<v['owned_bytes']<EVID and prevw<=v['epoch_ns']<out['observed_exit_epoch_ns'] and prevm<=v['mono_ns']<out['observed_exit_monotonic_ns']
print('PARTIAL',k,'actual native2 and limit96MiB, but no terminal/final/native PASS',H(r/'NONWIN.json'))
print('ENGINEERING TERMINAL NONWIN independent audit',sys.argv[1],H(R/'ENGINEERING-RESULT.json'),'outer samples',out['samples'])
