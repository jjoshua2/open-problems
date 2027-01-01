#!/usr/bin/env python3
"""One-shot exact checker launcher. No subject science is evaluated here."""
import hashlib,json,os,sys,time,signal,resource,subprocess,pathlib,re
P=pathlib.Path
M=1024*1024
AS=128*M; SUP=32*M; CHILD=96*M; SCRATCH=16*M; LOG=M
def require(c,m):
    if not c: raise ValueError(m)
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def tree_bytes(root):
    total=0
    for p in root.rglob('*'):
        require(not p.is_symlink(),'scratch symlink')
        if p.is_file():total+=p.stat().st_size
    return total
def unique(pairs):
    d={}
    for k,v in pairs:require(k not in d,'duplicate JSON');d[k]=v
    return d
def read(p):return json.loads(P(p).read_text(),object_pairs_hook=unique,parse_constant=lambda s:(_ for _ in ()).throw(ValueError('nonfinite')))
def write(p,obj):
    b=(json.dumps(obj,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
    require(tree_bytes(P('.'))+len(b)<=SCRATCH,'receipt reserve')
    with open(p,'xb') as f:
        f.write(b);f.flush();os.fsync(f.fileno())
def pins(man):
    rows={}
    for line in P(man).read_text().splitlines():
        m=re.fullmatch(r'([0-9a-f]{64})  ([a-zA-Z0-9_.-]+)',line);require(m,'manifest line')
        h,n=m.groups();p=P(n);require(n not in rows and p.is_file() and not p.is_symlink() and sha(p)==h,'manifest member')
        rows[n]=h
    return rows
def main():
    require(len(sys.argv)==3,'CLI: supervision config + digest')
    cfg=P(sys.argv[1]);require(sha(cfg)==sys.argv[2],'config digest')
    c=read(cfg)
    require(set(c)=={'mode','lane','cpu','start','hard','python','python_sha256','script_sha256','claim_commit','supervisor_sha256','fixture','fixture_sha256','prelock_sha256','auth_sha256','input_sha256'},'closed launch schema')
    mode=c['mode'];lane=c['lane'];cpu=c['cpu'];start=c['start'];hard=c['hard'];py=c['python']
    require(mode in ('fixture','fixture-nonzero','fixture-timeout','generic','target') and lane in ('A','B'),'mode/lane')
    require(type(cpu) is int and os.sched_getaffinity(0)=={cpu},'supervisor affinity')
    require(type(start) is int and type(hard) is int and hard>start and hard-start<=180 and start<=time.time()<hard-5,'absolute deadline')
    require(resource.getrlimit(resource.RLIMIT_AS)==(SUP,AS),'supervisor AS soft/hard')
    require(sha(__file__)==c['supervisor_sha256'],'supervisor pin')
    require(P(py).is_absolute() and P(py).is_file() and sha(py)==c['python_sha256'],'interpreter path pin')
    require(not any(P(n).exists() for n in ('LAUNCH.json','NATIVE.json','stdout','stderr')),'one-shot output paths')
    require(tree_bytes(P('.'))+2*LOG+2*M<=SCRATCH,'projected scratch')
    env={'PATH':os.path.dirname(py),'LANG':'C.UTF-8','LC_ALL':'C.UTF-8','PYTHONHASHSEED':'0','CPU':str(cpu),'START_EPOCH':str(start),'HARD_EPOCH':str(hard),'CAP_SECONDS':'180'}
    if mode.startswith('fixture'):
        require(c['fixture']=='fixture.py' and sha(c['fixture'])==c['fixture_sha256'] and all(c[k] is None for k in ('prelock_sha256','auth_sha256','input_sha256','script_sha256')),'fixture only')
        argv=[py,'-I','-B','fixture.py',mode]
    else:
        require(hard-start==180 and c['fixture'] is None and c['fixture_sha256'] is None and re.fullmatch('[0-9a-f]{40}',c['claim_commit']),'science clock and claim')
        require(sha('checker.py')==c['script_sha256'],'checker SHA')
        if mode=='generic':
            require(all(c[k] is None for k in ('prelock_sha256','auth_sha256','input_sha256')) and not any(P(n).exists() for n in ('SOURCE.json','AUTH.json','PRELOCK.sha256')),'generic cannot access input')
            argv=[py,'-I','-B','checker.py','generic']
        else:
            s,p,a=[c[k] for k in ('input_sha256','prelock_sha256','auth_sha256')]
            require(all(type(h) is str and re.fullmatch('[0-9a-f]{64}',h) for h in (s,p,a)),'target pins')
            require(sha('SOURCE.json')==s and sha('PRELOCK.sha256')==p and sha('AUTH.json')==a,'target bytes')
            rows=pins('PRELOCK.sha256')
            require(rows.get('checker.py')==c['script_sha256'] and rows.get('SOURCE.json')==s and rows.get('GENERIC.json')==sha('GENERIC.json'),'prelock rows')
            require(read('SOURCE.json')['claim_commit']==c['claim_commit'] and read('AUTH.json')['claim_commit']==c['claim_commit'],'claim binding')
            if lane=='A':
                env['DIAMOND_TARGET_TOKEN']=a
                argv=[py,'-I','-B','checker.py','target','SOURCE.json','PRELOCK.sha256','AUTH.json',s,p,a]
            else:
                argv=[py,'-I','-B','checker.py','target','--input','SOURCE.json','--input-sha256',s,'--prelock','PRELOCK.sha256','--prelock-sha256',p,'--authorization','AUTH.json','--authorization-sha256',a]
    start_mono=time.monotonic_ns(); start_real=time.time_ns()
    deadline=start_mono+max(0,int((hard-time.time()-5)*1e9))
    write('LAUNCH.json',{'mode':mode,'lane':lane,'argv':argv,'config_sha256':sha(cfg),'cpu':cpu,'supervisor_soft_as':SUP,'supervisor_hard_as':AS,'child_as':CHILD,'scratch':SCRATCH,'start':start,'hard':hard,'started_epoch_ns':start_real,'started_monotonic_ns':start_mono,'target_token_present':'DIAMOND_TARGET_TOKEN' in env})
    proc=None; reason=None; rc=None; spawned=False; peak_scratch=tree_bytes(P('.'))
    def child_limits():
        resource.setrlimit(resource.RLIMIT_AS,(CHILD,CHILD))
        resource.setrlimit(resource.RLIMIT_FSIZE,(LOG,LOG))
        os.sched_setaffinity(0,{cpu})
    def killgroup():
        if proc is not None and proc.poll() is None:
            try:os.killpg(proc.pid,signal.SIGTERM)
            except ProcessLookupError:pass
            try:proc.wait(timeout=.15)
            except subprocess.TimeoutExpired:
                try:os.killpg(proc.pid,signal.SIGKILL)
                except ProcessLookupError:pass
                proc.wait()
    def stop(signum,frame):raise InterruptedError('signal '+str(signum))
    signal.signal(signal.SIGTERM,stop);signal.signal(signal.SIGINT,stop)
    with open('stdout','xb') as so,open('stderr','xb') as se:
        try:
            require(time.monotonic_ns()<deadline and time.time()<hard-5,'pre-exec deadline')
            proc=subprocess.Popen(argv,cwd='.',env=env,stdout=so,stderr=se,start_new_session=True,preexec_fn=child_limits)
            spawned=True
            while proc.poll() is None:
                peak_scratch=max(peak_scratch,tree_bytes(P('.')))
                if peak_scratch>SCRATCH-2*M:reason='scratch';break
                if time.monotonic_ns()>=deadline or time.time()>=hard-5:reason='deadline';break
                time.sleep(.02)
        except (OSError,subprocess.SubprocessError,InterruptedError,ValueError) as e:reason=type(e).__name__+': '+str(e)
        finally:
            killgroup()
            if proc is not None:rc=proc.wait()
            child_end_mono=time.monotonic_ns();child_end_real=time.time_ns()
            so.flush();se.flush();os.fsync(so.fileno());os.fsync(se.fileno())
    ch=resource.getrusage(resource.RUSAGE_CHILDREN);su=resource.getrusage(resource.RUSAGE_SELF)
    ok=spawned and rc==0 and reason is None and child_end_mono<deadline and child_end_real<(hard-5)*10**9 and time.time()<hard-5 and resource.getrlimit(resource.RLIMIT_AS)==(SUP,AS) and (ch.ru_maxrss+su.ru_maxrss)*1024<=AS and tree_bytes(P('.'))<SCRATCH-2*M
    write('NATIVE.json',{'status':'PASS' if ok else 'STOP','mode':mode,'lane':lane,'spawned':spawned,'child_pid':None if proc is None else proc.pid,'native_rc':rc,'reason':reason,'completed_count':int(spawned),'stdout_sha256':sha('stdout'),'stderr_sha256':sha('stderr'),'child_maxrss_kib':ch.ru_maxrss,'supervisor_maxrss_kib':su.ru_maxrss,'child_end_epoch_ns':child_end_real,'child_end_monotonic_ns':child_end_mono,'supervisor_rlimit_as':list(resource.getrlimit(resource.RLIMIT_AS)),'child_utime':ch.ru_utime,'child_stime':ch.ru_stime,'peak_scratch_bytes_observed':peak_scratch,'final_scratch_before_receipt':tree_bytes(P('.')),'ended_epoch_ns':time.time_ns(),'ended_monotonic_ns':time.monotonic_ns(),'hard':hard})
    return 0 if ok else 1
if __name__=='__main__':sys.exit(main())
