"""Unrelated future generic fixture. No proof input or target."""
import argparse,hashlib,importlib.util,json,os,resource,signal,stat,subprocess,sys,time
from pathlib import Path as P
M=1024*1024
def req(ok,m):
    if not ok:raise ValueError(m)
def digest(b):return hashlib.sha256(b).hexdigest()
def tree_bytes(root):
    return sum(os.lstat(P(base)/n).st_size for base,ds,fs in os.walk(root,followlinks=False) for n in fs if stat.S_ISREG(os.lstat(P(base)/n).st_mode))
def main():
    p=argparse.ArgumentParser()
    for name in ('python','python-sha256','helper-sha256'):p.add_argument('--'+name,required=True)
    for name in ('cpu','start','hard'):p.add_argument('--'+name,type=int,required=True)
    a=p.parse_args();root=P.cwd()
    req(root==root.resolve() and root.name.startswith('stream-pin-generic'),'unique canonical toy root')
    req(root==P(__file__).resolve().parent,'fixture root')
    def guard(extra=0):
        req(a.hard-a.start==60 and a.start<=time.time()<a.hard-5,'fixture common clock')
        req(os.sched_getaffinity(0)=={a.cpu} and len(os.listdir('/proc/self/task'))==1,'one CPU/thread')
        req(resource.getrlimit(resource.RLIMIT_AS)==(32*M,128*M),'supervisor AS')
        req(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024<128*M and tree_bytes(root)+extra<16*M,'RSS/scratch')
    guard();helper=root/'stream_pin.py';req(helper.is_file() and not helper.is_symlink() and helper.stat().st_size<=64*1024,'small reviewed helper')
    # Small helper only. Root separately validates exact manifest/source before this fixture.
    req(digest(helper.read_bytes())==a.helper_sha256,'helper pin')
    spec=importlib.util.spec_from_file_location('stream_pin',helper);S=importlib.util.module_from_spec(spec);spec.loader.exec_module(S)
    work=root/'WORK';work.mkdir();out=[]
    def put(name,data):
        q=work/name;q.parent.mkdir(parents=True,exist_ok=True)
        with q.open('xb') as f:f.write(data)
        return q
    def reject(name,fn,reason):
        try:fn()
        except S.PinError as e:
            req(str(e) in ((reason,) if type(reason) is str else reason),'wrong rejection reason '+name+': '+str(e));out.append({'case':name,'reason':str(e)});return
        raise ValueError('accepted mutation '+name)
    def pin(q,data,cap=None):return S.stream_pin(str(q),digest(data),len(data) if cap is None else cap)
    empty=put('empty',b'');req(pin(empty,b'')['chunks']==0,'empty')
    toy=b'A'*S.CHUNK+b'B'*7;multi=put('multi',toy)
    realread=os.read;requests=[]
    def observe(fd,n):
        requests.append(n);return realread(fd,n)
    S.os.read=observe
    try:r=pin(multi,toy)
    finally:S.os.read=realread
    req(requests==[S.CHUNK,7] and r['size']==len(toy) and r['max_chunk']==S.CHUNK,'no excess chunk')
    out.extend([{'case':'empty','status':'ADMIT'},{'case':'multi_exact_remaining','status':'ADMIT','requests':requests}])
    partial=[]
    def partial_read(fd,n):
        b=realread(fd,min(n,4096));partial.append(len(b));return b
    S.os.read=partial_read
    try:r=pin(multi,toy)
    finally:S.os.read=realread
    req(sum(partial)==len(toy) and len(partial)>2 and 0<min(partial)<=max(partial)<=4096 and r['size']==len(toy),'nonzero partial reads exact')
    out.append({'case':'nonzero_partial_reads','status':'ADMIT','sizes':partial})
    fired=False
    def early_eof(fd,n):
        nonlocal fired
        if fired:return b''
        fired=True;return realread(fd,n)
    S.os.read=early_eof
    try:reject('early_eof',lambda:pin(multi,toy),'read-size')
    finally:S.os.read=realread
    req(fired,'early EOF mutation invoked')
    reject('wrong_digest',lambda:S.stream_pin(str(multi),'0'*64,len(toy)),'digest-mismatch')
    reject('wrong_pin_syntax',lambda:S.stream_pin(str(multi),'x',len(toy)),'trusted-sha')
    reject('cap',lambda:pin(multi,toy,len(toy)-1),'size-cap')
    reject('relative',lambda:S.stream_pin('WORK/multi',digest(toy)),'path-absolute')
    reject('double_slash',lambda:S.stream_pin('/'+str(multi),digest(toy)),'path-absolute')
    reject('dot_alias',lambda:S.stream_pin(str(work)+'/./multi',digest(toy)),'path-canonical')
    reject('internal_repeated_slash',lambda:S.stream_pin(str(work)+'//multi',digest(toy)),'path-canonical')
    reject('internal_parent_alias',lambda:S.stream_pin(str(work)+'/../WORK/multi',digest(toy)),'path-canonical')
    alias=work/'alias';alias.symlink_to(multi)
    reject('leaf_symlink',lambda:pin(alias,toy),'regular-file')
    dlink=work/'dlink';dlink.symlink_to(work,target_is_directory=True)
    reject('ancestor_symlink',lambda:pin(dlink/'multi',toy),'open-nofollow')
    os.mkfifo(work/'fifo');realopen=os.open
    def no_leaf_open(name):
        def wrapped(actual,flags,*args,**kwargs):
            req(actual!=name,'nonregular final leaf open attempted')
            return realopen(actual,flags,*args,**kwargs)
        return wrapped
    S.os.open=no_leaf_open('fifo')
    try:reject('fifo_preopen',lambda:pin(work/'fifo',b''),'regular-file')
    finally:S.os.open=realopen
    S.os.open=no_leaf_open(work.name)
    try:reject('directory_preopen',lambda:pin(work,b''),'regular-file')
    finally:S.os.open=realopen
    reject('missing',lambda:pin(work/'missing',b''),'open-nofollow')
    fixed=put('fixed',toy);fixed.write_bytes(b'C'*len(toy))
    reject('same_length_wrong_hash',lambda:pin(fixed,toy),'digest-mismatch')
    def mutate_after_read(path,mutation,reason,name):
        fired=False
        def wrapped(fd,n):
            nonlocal fired
            b=realread(fd,n)
            if not fired:fired=True;mutation()
            return b
        S.os.read=wrapped
        try:reject(name,lambda:pin(path,toy),reason)
        finally:S.os.read=realread
        req(fired,'mutation occurred')
    q=put('truncate',toy)
    mutate_after_read(q,lambda:q.write_bytes(b''),'read-size','truncation')
    q=put('grow',toy)
    def grow():
        with q.open('ab') as f:f.write(b'!')
    mutate_after_read(q,grow,'file-changed','growth')
    q=put('edit',toy)
    def edit():
        with q.open('r+b') as f:f.seek(S.CHUNK);f.write(b'!')
    mutate_after_read(q,edit,'file-changed','same_inode_edit')
    q=put('replace',toy);replacement=put('replacement',toy)
    mutate_after_read(q,lambda:os.replace(replacement,q),('file-changed','leaf-replaced'),'leaf_replace')
    q=put('ancestor/leaf',toy)
    def swap():
        q.parent.rename(work/'ancestor-old');q.parent.mkdir();q.write_bytes(toy)
    mutate_after_read(q,swap,'path-replaced','ancestor_replace')
    victim=put('preopen',toy);replacement=put('preopen-replacement',toy);realopen=os.open;fired=False
    def race(name,flags,*args,**kwargs):
        nonlocal fired
        if name=='preopen' and not fired:fired=True;os.replace(replacement,victim)
        return realopen(name,flags,*args,**kwargs)
    S.os.open=race
    try:reject('preopen_identity',lambda:pin(victim,toy),'open-identity')
    finally:S.os.open=realopen
    req(fired,'preopen replacement executed')
    def forbidden(*args,**kwargs):raise RuntimeError('opened before complete roster validation')
    rolepaths=[put(f'role-{i:02}',b'') for i in range(33)]
    over=[{'path':str(q),'sha256':digest(b''),'cap':0} for q in rolepaths]
    req(len(over)==33 and len({x['path'] for x in over})==33,'valid distinct overflow roster')
    S.os.open=forbidden
    valid={'path':str(multi),'sha256':digest(toy),'cap':len(toy)}
    try:
        reject('whole_roster_wrong_sha',lambda:S.stream_roles([valid,dict(valid,path=str(empty),sha256='bad')]),'trusted-sha')
        reject('whole_roster_duplicate',lambda:S.stream_roles([valid,valid]),'duplicate-role')
        reject('whole_roster_aggregate',lambda:S.stream_roles([dict(valid,cap=S.MAX_FILE),dict(valid,path=str(empty),cap=S.MAX_FILE),dict(valid,path=str(fixed),cap=1)]),'aggregate-cap')
        reject('whole_roster_noncanonical',lambda:S.stream_roles([valid,dict(valid,path='./bad')]),'path-absolute')
        reject('whole_roster_role_count',lambda:S.stream_roles(over),'roles')
    finally:S.os.open=realopen
    req(S.stream_roles([valid,{'path':str(empty),'sha256':digest(b''),'cap':0}])['total_bytes']==len(toy),'roster positive')
    out.append({'case':'whole_roster_positive','status':'ADMIT'})
    guard(2*M)
    # Actual interpreter digest is external trusted root input, never self-pinned.
    interp=S.stream_roles([{'path':a.python,'sha256':a.python_sha256,'cap':S.MAX_FILE}])['files'][0]
    req(interp['max_chunk']<=S.CHUNK,'interpreter chunk bound')
    out.append({'case':'actual_interpreter','status':'ADMIT','pin':interp})
    command=[a.python,'-I','-B','-c','import json,os,resource; print(json.dumps({"marker":"UNRELATED_STREAM_PIN","cpu":list(os.sched_getaffinity(0)),"as":list(resource.getrlimit(resource.RLIMIT_AS))},sort_keys=True))']
    def limit():
        resource.setrlimit(resource.RLIMIT_AS,(96*M,96*M));resource.setrlimit(resource.RLIMIT_FSIZE,(M,M));os.sched_setaffinity(0,{a.cpu})
    t=time.monotonic_ns();started=time.time_ns();guard(2*M)
    proc=None
    with (work/'launch.stdout').open('xb') as so,(work/'launch.stderr').open('xb') as se:
        try:
            guard(2*M);proc=subprocess.Popen(command,cwd=work,env={'PATH':str(P(a.python).parent),'LANG':'C.UTF-8'},stdout=so,stderr=se,start_new_session=True,preexec_fn=limit)
            rc=proc.wait(timeout=max(0.01,min(3,a.hard-5-time.time())))
        finally:
            if proc is not None and proc.poll() is None:
                try:os.killpg(proc.pid,signal.SIGKILL)
                except ProcessLookupError:pass
                proc.wait()
            so.flush();se.flush();os.fsync(so.fileno());os.fsync(se.fileno())
    ended=time.time_ns();endmono=time.monotonic_ns();req(ended<(a.hard-5)*10**9,'launch cutoff')
    so=work/'launch.stdout';se=work/'launch.stderr'
    req(so.stat().st_size<=4096 and se.stat().st_size==0,'fixture output budget')
    b=so.read_bytes();req(rc==0 and json.loads(b)=={'marker':'UNRELATED_STREAM_PIN','cpu':[a.cpu],'as':[96*M,96*M]},'native marker/exit')
    ch=resource.getrusage(resource.RUSAGE_CHILDREN);own=resource.getrusage(resource.RUSAGE_SELF)
    req(ch.ru_maxrss>0 and (ch.ru_maxrss+own.ru_maxrss)*1024<=128*M,'aggregate RSS')
    guard()
    print(json.dumps({'scope':'UNRELATED_GENERIC_ONLY','status':'PASS','cases':out,'native':{'argv':command,'exit':rc,'pid':proc.pid,'stdout_sha256':digest(b),'stderr_sha256':digest(b''),'started_epoch_ns':started,'ended_epoch_ns':ended,'started_monotonic_ns':t,'ended_monotonic_ns':endmono,'child_RSS_KiB':ch.ru_maxrss,'supervisor_RSS_KiB':own.ru_maxrss,'soft_as':32*M,'hard_as':128*M,'child_as':96*M}},sort_keys=True),flush=True)
if __name__=='__main__':main()
