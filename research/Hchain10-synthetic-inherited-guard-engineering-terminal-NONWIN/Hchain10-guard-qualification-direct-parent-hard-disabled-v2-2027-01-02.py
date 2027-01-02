#!/usr/bin/env python3
"""Direct outer native observer for isolated Hchain10 synthetic guard engineering only. HARD DISABLED."""
import time
ENTRY_EPOCH=time.time_ns();ENTRY_MONO=time.monotonic_ns()
import os,sys,resource,signal,hashlib,json,stat,ctypes,shutil,re
from pathlib import Path as P
ENABLED=False
T=P('/tmp');X=T/'Hchain10-guard-qualification-source-activation-20270102';S=T/'Hchain10-guard-qualification-synthetic-20270102';R=T/'Hchain10-guard-qualification-root-native-20270102';D=T/'Hchain10-guard-qualification-parent-direct-20270102'
PY=P('/opt/codex/runtimes/codex-primary-runtime/dependencies/python/bin/python3.12');PY_SHA='ffa91f4fb142089dcfe1b2b874ce8641ef1a6f55c2505b8a81ca687ed7b8e796'
RELEASE='fc92b98cdc3ca533d924acf81c7a095057657999dbc4603521a9633b20d40c4b';SCOPE='Hchain10-synthetic-inherited-guard-engineering';CLAIM='d2c423ea04ba21eba4d67453fc2703576d11b55e';CG='e3fdb67a3b19f1729176e230788efdb225c43001';CS='fd9a977696c79e872cfbb54e8e301d1262649fc13825bbbfdf74bbe5c0666058'
OBS='05aa94c19bf71e9c2ffeaab74fafe4d6c362383d3c4cef132e2e222e2558b8f9';CHILD='cec9ec04c3363729fceccec348770f2c7df183fdab8d95e3c8e9bef135bae132'
ROLES={'observer.py','child.py','observer-hard-disabled.py','child-hard-disabled.py','OBSERVER-REVIEW.md','CHILD-REVIEW.md','ACTIVATION-REVIEW.md','FIXTURES.json','CLAIM.md'}
CASES=('EXACT_POSITIVE','CORE_HARD_MISMATCH','AS_MISMATCH','FSIZE_MISMATCH','CPU_MISMATCH','AFFINITY_EXPECTATION_MISMATCH','ROLE_EXTRA','ROLE_HASH')
CAP=30*10**9;CPU=4;AS=128<<20;SCR=16<<20;EVID=14<<20;FREE=32<<20
CLOCK=dict(start_ns=ENTRY_EPOCH,start_mono_ns=ENTRY_MONO,hard_ns=ENTRY_EPOCH+CAP,hard_mono_ns=ENTRY_MONO+CAP)
RL={'CORE':resource.RLIMIT_CORE,'AS':resource.RLIMIT_AS,'FSIZE':resource.RLIMIT_FSIZE,'CPU':resource.RLIMIT_CPU}
def need(v,r):
 if not v:raise RuntimeError(r)
def can(v):return (json.dumps(v,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def H(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def J(p):
 def pairs(x):
  d={}
  for k,v in x:need(k not in d,'DUP_KEY');d[k]=v
  return d
 return json.loads(p.read_bytes(),object_pairs_hook=pairs,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('NONFINITE')))
def live():
 w=time.time_ns();m=time.monotonic_ns()
 need(ENTRY_EPOCH<=w<CLOCK['hard_ns']and ENTRY_MONO<=m<CLOCK['hard_mono_ns'],'OUTER_30S');return w,m
def regular(p):
 z=p.lstat();need(stat.S_ISREG(z.st_mode)and z.st_nlink==1 and z.st_uid==os.getuid(),'ROLE');return z
def owned():
 n=regular(P(__file__)).st_size
 for p in (X,S,R,D):
  if p.exists():
   for q in p.rglob('*'):
    try:z=q.lstat()
    except FileNotFoundError:
     # The only deliberate unlink/replacement is immutable synthetic role corruption case 8.
     need(q==S/'08-ROLE_HASH'/'DATA-B.bin','MISSING_OWNED_ROLE');continue
    if stat.S_ISDIR(z.st_mode):continue
    need(stat.S_ISREG(z.st_mode)and z.st_nlink==1 and z.st_uid==os.getuid(),'ROLE');n+=z.st_size
 return n
def space(extra=0):
 n=owned();need(n+extra<EVID and n+extra<SCR and shutil.disk_usage(T).free>=FREE+extra,'OUTER_SPACE');return n
def put(p,v):
 b=can(v);space(len(b))
 with p.open('xb')as f:need(f.write(b)==len(b),'WRITE');f.flush();os.fsync(f.fileno())
 need(p.read_bytes()==b,'READBACK');space()
def proc(pid):
 try:
  x=(P('/proc')/str(pid)/'stat').read_text().rpartition(')')[2].split();return int(x[1]),int(x[19]),x[0]
 except(FileNotFoundError,ProcessLookupError):return None
def tree():
 d={}
 for x in P('/proc').iterdir():
  if x.name.isdecimal():
   k=int(x.name);v=proc(k)
   if v:d[k]=v
 seen={os.getpid()}
 while True:
  nxt=seen|{k for k,v in d.items()if v[0]in seen}
  if nxt==seen:break
  seen=nxt
 return {k:d[k][1]for k in seen if k in d}
def memory(k,b):
 st=proc(k)
 if not st or st[1]!=b:return None
 if st[2]=='Z':return [0,0]
 try:
  ls=(P('/proc')/str(k)/'status').read_text().splitlines()
  a=[int(next(l.split()[1]for l in ls if l.startswith(z+':')))*1024 for z in ('VmSize','VmRSS')]
 except(FileNotFoundError,ProcessLookupError,StopIteration):return None
 st2=proc(k)
 return a if st2 and st2[1]==b else None
def limits():return {k:list(resource.getrlimit(v))for k,v in RL.items()}
def enough(a,b):return a==resource.RLIM_INFINITY or a>=b
def signal_owned(k,b):
 fd=None
 try:
  fd=os.pidfd_open(k,0);v=proc(k)
  if v and v[1]==b:signal.pidfd_send_signal(fd,signal.SIGKILL)
 except(ProcessLookupError,FileNotFoundError):pass
 finally:
  if fd is not None:os.close(fd)
def cleanup(pid,birth,reaped,observed):
 deadline=time.monotonic_ns()+10**9;direct=None;errors=[]
 while True:
  try:
   ids=tree();ids.pop(os.getpid(),None)
   # Previously observed same-birth descendants may now be adopted after observer exit.
   for k,b in observed.items():
    z=proc(k)
    if z and z[1]==b:ids[k]=b
   if pid is not None and not reaped:
    z=proc(pid)
    if z and z[0]==os.getpid() and (birth is None or birth==z[1]):ids[pid]=z[1]
   for k,b in sorted(ids.items(),reverse=True):
    try:signal_owned(k,b)
    except(OSError,ValueError)as ex:errors.append(repr(ex))
   if pid is not None and not reaped:
    try:
     k,st,ru=os.wait4(pid,os.WNOHANG)
     if k:direct=(st,ru);reaped=True
    except ChildProcessError:errors.append('DIRECT_WAIT4_MISSING');reaped=True
   if pid is None or reaped:
    while True:
     try:k,_,_=os.wait4(-1,os.WNOHANG)
     except ChildProcessError:break
     if not k or time.monotonic_ns()>=deadline:break
   residual=tree();residual.pop(os.getpid(),None)
   for k,b in observed.items():
    z=proc(k)
    if z and z[1]==b:residual[k]=b
   if not residual and(pid is None or reaped):return direct,residual,errors
  except(OSError,ValueError,IndexError)as ex:errors.append(repr(ex))
  if time.monotonic_ns()>=deadline:break
  time.sleep(.002)
 residual=tree();residual.pop(os.getpid(),None)
 for k,b in observed.items():
  z=proc(k)
  if z and z[1]==b:residual[k]=b
 return direct,residual,errors
def main():
 need(ENABLED and len(sys.argv)==2 and re.fullmatch('[0-9a-f]{64}',sys.argv[1]),'DISABLED_OR_CLI')
 release=sys.argv[1];need(release==RELEASE,'RELEASE_PIN');need(not S.exists()and not R.exists()and not D.exists(),'FRESH_SCOPE')
 need(set(q.name for q in X.iterdir())==ROLES|{'RELEASE.json'}and all(regular(q)for q in X.iterdir()),'CAPSULE')
 rel=J(X/'RELEASE.json');need(H(X/'RELEASE.json')==release and set(rel)=={'scope','claim_commit','claim_git','roles','interpreter_sha'} and rel['scope']==SCOPE and rel['claim_commit']==CLAIM and rel['claim_git']==CG and set(rel['roles'])==ROLES and all(H(X/k)==v for k,v in rel['roles'].items())and H(X/'CLAIM.md')==CS and rel['roles']['observer.py']==OBS and rel['roles']['child.py']==CHILD and rel['interpreter_sha']==PY_SHA==H(PY) and PY.resolve()==PY,'RELEASE')
 inherited=limits();need(enough(inherited['CORE'][1],4096)and all(enough(inherited[k][i],v)for k,v in [('AS',AS),('FSIZE',SCR),('CPU',60)]for i in (0,1)),'HOST_LIMIT_UNAVAILABLE')
 need(ctypes.CDLL(None,use_errno=True).prctl(36,1,0,0,0)==0 and set(tree())=={os.getpid()},'SUBREAPER')
 resource.setrlimit(RL['CORE'],(0,inherited['CORE'][1]))
 for k,v in [('AS',AS),('FSIZE',SCR),('CPU',60)]:resource.setrlimit(RL[k],(v,v))
 os.sched_setaffinity(0,{CPU});actual=limits();need(actual=={'CORE':[0,inherited['CORE'][1]],'AS':[AS,AS],'FSIZE':[SCR,SCR],'CPU':[60,60]}and os.sched_getaffinity(0)=={CPU},'HOST_LIMIT_SET')
 D.mkdir(mode=0o700);space();live()
 put(D/'PREFLIGHT.json',dict(scope=SCOPE,claim_commit=CLAIM,release_sha=release,clock=CLOCK,inherited=inherited,actual=actual,affinity=[CPU],raw_limits=P('/proc/self/limits').read_text(),parent_sha=H(P(__file__))))
 out=D/'OBSERVER.stdout';err=D/'OBSERVER.stderr';mon=D/'MONITOR.jsonl';o=out.open('xb',buffering=0);e=err.open('xb',buffering=0);f=mon.open('xb',buffering=0)
 argv=[str(PY),'-I','-B',str(X/'observer.py'),'--release-sha',release];launch,lm=live();pid=os.fork()
 if pid==0:
  try:
   os.dup2(o.fileno(),1);os.dup2(e.fileno(),2);os.setsid()
   os.execve(str(PY),argv,{'PATH':'/usr/bin:/bin','LANG':'C','LC_ALL':'C','HOME':'/tmp'})
  except BaseException as ex:
   try:os.write(2,(repr(ex)+'\n').encode())
   except OSError:pass
   os._exit(125)
 birth=None;reaped=False;st=ru=None;guard=None;observed={};samples=0;peakas=peakrss=peakowned=0;cleanup_errors=[];residual={}
 try:
  z=proc(pid);need(z and z[0]==os.getpid(),'DIRECT_BIRTH');birth=z[1]
  o.close();e.close()
  need(birth is not None,'DIRECT_BIRTH')
  while True:
   k,s,u=os.wait4(pid,os.WNOHANG)
   if k:st=s;ru=u;reaped=True;break
   w,m=live();ids=tree();observed.update({k:b for k,b in ids.items()if k!=os.getpid()});rows=[]
   for k,b in ids.items():
    a=memory(k,b)
    if a is not None:rows.append([k,b,*a])
   bb=space()
   if len(rows)==len(ids)and len(rows)>1 and any(k==pid and b==birth and aa>0 and rr>0 for k,b,aa,rr in rows):
    aa=sum(v[2]for v in rows);rr=sum(v[3]for v in rows);need(0<aa<=AS and 0<rr<AS,'OUTER_AGGREGATE_MEMORY')
    rec=dict(epoch_ns=w,mono_ns=m,AS=aa,RSS=rr,owned=bb,tree=rows);b=can(rec);space(len(b));need(f.write(b)==len(b),'MONITOR_WRITE')
    samples+=1;peakas=max(peakas,aa);peakrss=max(peakrss,rr);peakowned=max(peakowned,bb)
   time.sleep(.005)
  en,em=live();residual=tree();residual.pop(os.getpid(),None)
  for k,b in observed.items():
   z=proc(k)
   if z and z[1]==b:residual[k]=b
  need(not residual,'OUTER_RESIDUAL')
 except BaseException as ex:
  guard=repr(ex);z,residual,cleanup_errors=cleanup(pid,birth,reaped,observed)
  if z is not None:st,ru=z;reaped=True
  en=time.time_ns();em=time.monotonic_ns()
 finally:
  for q in (o,e):
   if not q.closed:q.close()
  f.flush();os.fsync(f.fileno());f.close()
 rc=os.waitstatus_to_exitcode(st)if st is not None else None
 ownh=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
 valid=False;result_sha=None
 if guard is None:
  try:
   need(rc==0 and samples>0 and ru.ru_maxrss*1024+ownh<AS and err.stat().st_size==0 and out.stat().st_size==0,'OUTER_NATIVE')
   need(H(X/'RELEASE.json')==release and all(H(X/k)==v for k,v in rel['roles'].items()),'RELEASE_MUTATION')
   p=R/'ENGINEERING-RESULT.json';result=J(p);result_sha=H(p);c=result['clock']
   need(result['status']=='PASS' and result['scope']==SCOPE and result['claim_commit']==CLAIM and result['remaining_processes']==[] and tuple(x['case']for x in result['cases'])==CASES,'OBSERVER_RESULT')
   need(c['hard_ns']-c['start_ns']==c['hard_mono_ns']-c['start_mono_ns']==CAP and launch<=c['start_ns']<=en and lm<=c['start_mono_ns']<=em,'OBSERVER_CLOCK')
   for i,x in enumerate(result['cases']):
    q=R/f'{i+1:02d}-{x["case"]}';z=J(q/'NATIVE.json');need(H(q/'NATIVE.json')==x['native_sha'] and H(S/q.name/'FINAL.sha256')==x['final_sha']==z['final_sha'] and z['status']=='PASS' and z['native_exit']==(0 if i==0 else 2)and z['remaining_processes']==[],'CASE_NATIVE')
   live();space();valid=True
  except BaseException as ex:guard=repr(ex)
 residual=tree();residual.pop(os.getpid(),None)
 if residual:
  valid=False;guard=guard or 'OUTER_FINAL_RESIDUE';_,residual,extra=cleanup(pid,birth,True,observed);cleanup_errors+=extra
 result=dict(status='PASS'if valid else'NONWIN',scope=SCOPE,claim_commit=CLAIM,release_sha=release,observer_sha=OBS,parent_sha=H(P(__file__)),clock=CLOCK,pid=pid,birth=birth,argv=argv,launch_epoch_ns=launch,launch_mono_ns=lm,observed_exit_epoch_ns=en,observed_exit_monotonic_ns=em,native_exit=rc,guard_stop=guard,remaining_processes=sorted(residual.items()),cleanup_errors=cleanup_errors,native_cpu_s=ru.ru_utime+ru.ru_stime if ru else None,wait4_HWM=ru.ru_maxrss*1024 if ru else None,parent_HWM=ownh,samples=samples,peak_AS=peakas,peak_RSS=peakrss,peak_owned=peakowned,monitor_sha=H(mon),stdout_sha=H(out),stderr_sha=H(err),preflight_sha=H(D/'PREFLIGHT.json'),result_sha=result_sha)
 put(D/'DIRECT-NATIVE.json',result)
 if valid:
  try:
   live();space();need(set(tree())=={os.getpid()} and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024+ru.ru_maxrss*1024<AS,'POSTSEAL_CAP')
  except BaseException as ex:
   _,rem,errors=cleanup(pid,birth,True,observed)
   try:put(D/'POSTSEAL-NONWIN.json',dict(status='NONWIN',reason=repr(ex),remaining_processes=sorted(rem.items()),cleanup_errors=errors))
   except BaseException:pass
   raise
 return 0 if valid else 1
if __name__=='__main__':
 raise RuntimeError('HARD DISABLED: Hchain10 synthetic guard outer exact independent source review and root sole activation required')
