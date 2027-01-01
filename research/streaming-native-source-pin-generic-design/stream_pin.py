"""Prospective bounded stable-file digest utility; no I/O on import."""
import hashlib,os,stat,re
from pathlib import PurePosixPath
CHUNK=64*1024
MAX_FILE=64*1024*1024
MAX_TOTAL=128*1024*1024
MAX_ROLES=32
class PinError(ValueError):pass
def req(ok,reason):
    if not ok:raise PinError(reason)
def stamp(st):
    return (st.st_dev,st.st_ino,st.st_mode,st.st_size,st.st_mtime_ns,st.st_ctime_ns)
def directory_id(st):
    return (st.st_dev,st.st_ino,stat.S_IFMT(st.st_mode))
def parts(path):
    req(type(path) is str and path.startswith('/') and not path.startswith('//') and path!='/','path-absolute')
    p=PurePosixPath(path)
    req(str(p)==path and p.is_absolute() and len(p.parts)>1 and '..' not in p.parts and
        '\\' not in path and all(ord(c)>=32 and ord(c)!=127 for c in path),'path-canonical')
    return p.parts[1:]
def open_chain(path):
    names=parts(path);flags=os.O_RDONLY|os.O_DIRECTORY|os.O_NOFOLLOW|os.O_CLOEXEC
    fd=os.open('/',flags);ids=[directory_id(os.fstat(fd))]
    try:
        for name in names[:-1]:
            nxt=os.open(name,flags,dir_fd=fd);os.close(fd);fd=nxt
            ids.append(directory_id(os.fstat(fd)))
        # Reject nonregular types before opening even O_NONBLOCK (FIFO/devices).
        pre=os.stat(names[-1],dir_fd=fd,follow_symlinks=False)
        req(stat.S_ISREG(pre.st_mode),'regular-file')
        leaf=os.open(names[-1],os.O_RDONLY|os.O_NOFOLLOW|os.O_NONBLOCK|os.O_CLOEXEC,dir_fd=fd)
        try:
            actual=os.fstat(leaf)
            req(stat.S_ISREG(actual.st_mode) and stamp(actual)==stamp(pre),'open-identity')
            return fd,leaf,names[-1],tuple(ids),pre
        except BaseException:
            os.close(leaf);raise
    except BaseException:
        os.close(fd);raise
def stream_pin(path,trusted_sha256,cap=MAX_FILE):
    req(type(trusted_sha256) is str and re.fullmatch('[0-9a-f]{64}',trusted_sha256) is not None,'trusted-sha')
    req(type(cap) is int and 0<=cap<=MAX_FILE,'file-cap')
    parent=leaf=None
    try:
        try:parent,leaf,name,parents,pre=open_chain(path)
        except OSError as e:raise PinError('open-nofollow') from e
        req(stat.S_ISREG(pre.st_mode),'regular-file')
        req(0<=pre.st_size<=cap,'size-cap')
        h=hashlib.sha256();n=chunks=maxchunk=0
        while n<pre.st_size:
            remaining=pre.st_size-n
            try:b=os.read(leaf,min(CHUNK,remaining))
            except OSError as e:raise PinError('read-error') from e
            req(0<len(b)<=remaining,'read-size')
            n+=len(b);chunks+=1;maxchunk=max(maxchunk,len(b))
            req(n<=cap and n<=pre.st_size,'read-size')
            h.update(b)
        req(n==pre.st_size and stamp(os.fstat(leaf))==stamp(pre),'file-changed')
        try:current=os.stat(name,dir_fd=parent,follow_symlinks=False)
        except OSError as e:raise PinError('leaf-replaced') from e
        req(stamp(current)==stamp(pre),'leaf-replaced')
        p2=f2=None
        try:
            try:p2,f2,_,ids2,_=open_chain(path)
            except OSError as e:raise PinError('path-replaced') from e
            req(ids2==parents and stamp(os.fstat(f2))==stamp(pre),'path-replaced')
        finally:
            if f2 is not None:os.close(f2)
            if p2 is not None:os.close(p2)
        digest=h.hexdigest();req(digest==trusted_sha256,'digest-mismatch')
        return {'path':path,'sha256':digest,'size':n,'chunks':chunks,'max_chunk':maxchunk,'identity':list(stamp(pre)),'ancestors':[list(x) for x in parents]}
    finally:
        if leaf is not None:os.close(leaf)
        if parent is not None:os.close(parent)
def stream_roles(approved):
    # Closed caller-populated literal role map, no discovery. Caller separately
    # verifies exact trusted manifest and scope before passing paths.
    req(type(approved) is list and 1<=len(approved)<=MAX_ROLES,'roles')
    seen=set();budget=0;checked=[]
    for x in approved:
        req(type(x) is dict and set(x)=={'path','sha256','cap'},'role-schema')
        path=x['path'];parts(path);req(path not in seen,'duplicate-role');seen.add(path)
        req(type(x['cap']) is int and 0<=x['cap']<=MAX_FILE,'file-cap')
        req(type(x['sha256']) is str and re.fullmatch('[0-9a-f]{64}',x['sha256']) is not None,'trusted-sha')
        budget+=x['cap'];req(budget<=MAX_TOTAL,'aggregate-cap')
        checked.append((path,x['sha256'],x['cap']))
    # All paths, exact digest syntax, role count and conservative total caps
    # validated before opening even the first leaf.
    total=0;out=[]
    for path,digest,cap in checked:
        result=stream_pin(path,digest,cap)
        total+=result['size'];out.append(result)
        req(total<=budget,'aggregate-cap')
    return {'total_bytes':total,'files':out}
