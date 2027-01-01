"""Opt-in native contract metadata and bounded unrelated production-path harness.
No actual proof access. The outer reviewer must independently ensure toy-only OS isolation.
"""
import argparse,ast,hashlib,json,os,re,resource,signal,stat,subprocess,sys,time
from pathlib import Path,PurePosixPath
SRC_CAP=2<<20; META_CAP=1<<20; TOTAL_CAP=12<<20; OUT_CAP=16<<20
MEM=128<<20; LOG_CAP=64<<10; HARD=60
ROLE_FILES={'preflight.py':'harness','consumer.py':'consumer','fixture.py':'fixture','toy_producer.py':'producer'}
ENTRY='import runpy,sys,pathlib; p=pathlib.Path(sys.argv[1]).resolve(); sys.path.insert(0,str(p.parent)); sys.argv=sys.argv[1:]; runpy.run_path(str(p),run_name="__main__")'
class Hold(ValueError):pass
def require(ok,msg):
    if not ok:raise Hold(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def canonical(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def strict(raw):
    def unique(pairs):
        d={}
        for k,v in pairs:require(k not in d,'duplicate JSON key');d[k]=v
        return d
    return json.loads(raw,object_pairs_hook=unique,parse_constant=lambda _:(_ for _ in ()).throw(Hold('nonfinite JSON')),parse_float=lambda _:(_ for _ in ()).throw(Hold('float JSON')))
def hexsha(s):return type(s) is str and re.fullmatch(r'[0-9a-f]{64}',s) is not None
def rel(s):
    require(type(s) is str and all(33<=ord(c)<=126 for c in s) and '\\' not in s,'invalid path text')
    p=PurePosixPath(s);require(p.parts and not p.is_absolute() and '..' not in p.parts and str(p)==s,'noncanonical relative path');return p
def canonical_root(path):
    p=Path(path).absolute()
    for q in [*reversed(p.parents),p]:require(not q.is_symlink(),'root symlink')
    require(p.resolve()==p and p.is_dir(),'canonical root');return p
class Reader:
    def __init__(self,root):self.root=canonical_root(root);self.total=0;self.opened=set()
    def read(self,n,cap,expected,allow_empty=False):
        require(hexsha(expected),'externally pinned SHA')
        q=self.root
        for x in rel(n).parts:
            q=q/x;require(not q.is_symlink(),'symlink component')
        require(q.resolve().is_relative_to(self.root) and n not in self.opened,'escape or duplicate read')
        fd=os.open(q,os.O_RDONLY|os.O_NOFOLLOW)
        try:
            st=os.fstat(fd);require(stat.S_ISREG(st.st_mode) and (0 if allow_empty else 1)<=st.st_size<=cap and self.total+st.st_size<=TOTAL_CAP,'input cap/type')
            with os.fdopen(fd,'rb',closefd=False) as f:b=f.read(cap+1)
            st2=os.fstat(fd);require(len(b)==st.st_size==st2.st_size and st.st_mtime_ns==st2.st_mtime_ns and st.st_ino==st2.st_ino,'input changed')
            require(sha(b)==expected,'file digest '+n);self.total+=len(b);self.opened.add(n);return b
        finally:os.close(fd)
def role_mapping(r):
    require(type(r) is dict and set(r)=={'schema','files'} and r['schema']=='native-roles-v1' and type(r['files']) is list,'role schema')
    files={}
    for item in r['files']:
        require(type(item) is dict and set(item)=={'role','path','sha256'},'file role fields')
        n=item['path'];rel(n)
        require(n in ROLE_FILES and n not in files and item['role']==ROLE_FILES[n] and hexsha(item['sha256']),'closed role mapping')
        files[n]=item['sha256']
    require(set(files)==set(ROLE_FILES),'complete role mapping')
    return files
def metadata(root,contract_sha,roles_sha):
    # Trusted digests are arguments, not recovered from the untrusted files.
    rd=Reader(root);c=strict(rd.read('contract.json',META_CAP,contract_sha));r=strict(rd.read('roles.json',META_CAP,roles_sha))
    require(type(c) is dict and set(c)=={'schema','scope','roles_sha256','launch','dependencies','ast_binding','expected_cases'},'contract schema')
    require(c['schema']=='native-contract-v1' and c['scope']=='TOY_ONLY' and c['roles_sha256']==roles_sha,'contract scope')
    require(c['launch']=={'entry':'fixture.py','argv':['-I','-B','-c',ENTRY,'fixture.py','{case}']} and c['dependencies']==['consumer.py'],'exact launch/dependencies')
    require(c['ast_binding']=={'source':'toy_producer.py','name':'PAYLOAD','type':'bytes'},'closed AST metadata contract')
    files=role_mapping(r);source={}
    for n,h in files.items():source[n]=rd.read(n,SRC_CAP,h)
    require(Path(__file__).resolve()==rd.root/'preflight.py' and sha(source['preflight.py'])==files['preflight.py'],'exact running harness')
    # Source AST parses the literal into memory; inspect only node shape and type.
    t=ast.parse(source['toy_producer.py']);x=[z for z in t.body if isinstance(z,ast.Assign) and len(z.targets)==1 and isinstance(z.targets[0],ast.Name) and z.targets[0].id=='PAYLOAD']
    require(len(x)==1 and isinstance(x[0].value,ast.Constant) and type(x[0].value.value) is bytes,'producer binding/type mismatch')
    permitted=x[0].targets[0]
    for z in ast.walk(t):
        if isinstance(z,ast.Name) and z.id=='PAYLOAD' and not isinstance(z.ctx,ast.Load):require(z is permitted,'global binding')
        if isinstance(z,ast.alias):require(z.asname!='PAYLOAD' and z.name.split('.')[0]!='PAYLOAD','alias binding')
        if isinstance(z,ast.arg):require(z.arg!='PAYLOAD','argument binding')
        if isinstance(z,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef,ast.ExceptHandler,ast.MatchAs,ast.MatchStar)):require(z.name!='PAYLOAD','named binding')
        if isinstance(z,ast.MatchMapping):require(z.rest!='PAYLOAD','match binding')
        if isinstance(z,(ast.Global,ast.Nonlocal)):require('PAYLOAD' not in z.names,'declaration binding')
        if isinstance(z,ast.Attribute) and z.attr=='PAYLOAD' and not isinstance(z.ctx,ast.Load):raise Hold('attribute binding')
        if type(z).__name__ in ('TypeVar','ParamSpec','TypeVarTuple'):require(z.name!='PAYLOAD','type binding')
    cases=c['expected_cases'];require(type(cases) is list and 1<=len(cases)<=48,'ordered roster cap')
    seen=set()
    for x in cases:
        require(type(x) is dict and set(x)=={'id','expected','reason'} and type(x['id']) is str and re.fullmatch(r'[a-z0-9-]{1,50}',x['id']) and x['id'] not in seen,'case id/schema')
        require(x['expected'] in ('ADMIT','REJECT') and type(x['reason']) is str and re.fullmatch(r'[a-z0-9-]{1,50}',x['reason']),'case outcome/reason')
        require((x['expected']=='ADMIT')==(x['reason']=='ok'),'case reason/status')
        seen.add(x['id'])
    return rd.root,c,files,rd.total
def observation(rc,out,err,want):
    require(type(rc) is int and rc==(0 if want['expected']=='ADMIT' else 23),'native exit mismatch')
    require(type(out) is bytes and type(err) is bytes and len(out)<=LOG_CAP and not err,'stderr/log cap')
    require(out.endswith(b'\n') and out.count(b'\n')==1,'single observed JSON line')
    x=strict(out);require(type(x) is dict and set(x)=={'case','observed','reason'},'observed fields')
    require(all(type(x[k]) is str for k in x),'observed types')
    require(x=={'case':want['id'],'observed':want['expected'],'reason':want['reason']},'observed outcome/reason mismatch')
    return x
def limits(start):
    require(time.monotonic()-start<HARD-1,'absolute runtime cap')
    require(len(os.sched_getaffinity(0))==1 and 0<resource.getrlimit(resource.RLIMIT_AS)[0]<=MEM,'CPU/AS cap')
    require(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024<MEM,'RSS cap')
def child_limits():
    os.setsid();resource.setrlimit(resource.RLIMIT_CPU,(2,2));resource.setrlimit(resource.RLIMIT_FSIZE,(LOG_CAP,LOG_CAP))
def no_overwrite(p,b):
    with p.open('xb') as f:f.write(b);f.flush();os.fsync(f.fileno())
def size_of_dir(p):return sum(q.stat().st_size for q in p.iterdir() if q.is_file())
def sandbox(root,contract_sha,roles_sha,sandbox_sha):
    # Trusted external reviewer receipt. Tool cannot prove OS isolation itself.
    rd=Reader(root);s=strict(rd.read('sandbox.json',META_CAP,sandbox_sha))
    require(type(s) is dict and set(s)=={'schema','scope','contract_sha256','roles_sha256','runtime_root','interpreter','reviewer_status','network','physical_mounts','local_roles_only'},'external sandbox fields')
    require(s['schema']=='native-sandbox-review-v1' and s['scope']=='TOY_ONLY' and s['contract_sha256']==contract_sha and s['roles_sha256']==roles_sha and s['reviewer_status']=='INDEPENDENTLY_VERIFIED' and s['network']=='DENIED' and s['physical_mounts']=='ABSENT' and s['local_roles_only'] is True,'external sandbox scope')
    require(type(s['runtime_root']) is str and Path(s['runtime_root']).is_absolute() and str(Path(s['runtime_root']))==s['runtime_root'] and type(s['interpreter']) is str and Path(s['interpreter']).is_absolute() and str(Path(s['interpreter']))==s['interpreter'],'runtime paths')
    return s,rd.total
def evidence_manifest(out,names):
    return ''.join(sha((out/n).read_bytes())+'  '+n+'\n' for n in sorted(names)).encode()
def runspec(s,case):
    return [s['interpreter'],'-I','-B','-c',ENTRY,'fixture.py',case]
def run(root,contract_sha,roles_sha,sandbox_sha):
    begin=time.monotonic_ns();start=begin/10**9;limits(start)
    epoch=time.time_ns();root,c,files,n=metadata(root,contract_sha,roles_sha)
    s,sbytes=sandbox(root,contract_sha,roles_sha,sandbox_sha);require(n+sbytes<=TOTAL_CAP,'aggregate input')
    require(str(root)==s['runtime_root'] and str(Path(sys.executable).resolve())==s['interpreter'],'reviewed runtime root/interpreter')
    require({x.name for x in root.iterdir()}==set(ROLE_FILES)|{'contract.json','roles.json','sandbox.json'},'toy-only root inventory')
    out=root/'OUT';out.mkdir();rows=[];names=[];ok=False;failure=None
    try:
        for want in c['expected_cases']:
            limits(start);tag=want['id'];base=out/tag
            stdout=base.with_suffix('.stdout');stderr=base.with_suffix('.stderr')
            argv=runspec(s,tag);env={'LC_ALL':'C','PATH':'/usr/bin:/bin','HOME':str(root),'TMPDIR':str(out)}
            t=time.monotonic_ns()
            with stdout.open('xb') as so,stderr.open('xb') as se:
                p=subprocess.Popen(argv,cwd=root,env=env,stdout=so,stderr=se,preexec_fn=child_limits)
                try:rc=p.wait(timeout=min(3,max(.01,HARD-1-(time.monotonic()-start))))
                except subprocess.TimeoutExpired:
                    try:os.killpg(p.pid,signal.SIGKILL)
                    except ProcessLookupError:pass
                    rc=p.wait()
            ob=stdout.read_bytes();eb=stderr.read_bytes();end=time.monotonic_ns()
            native={'schema':'native-observation-v2','scope':'TOY_ONLY','case':tag,'argv':argv,'cwd':str(root),'exit':rc,'stdout_sha256':sha(ob),'stderr_sha256':sha(eb),'stdout_bytes':len(ob),'stderr_bytes':len(eb),'start_ns':t,'end_ns':end,'fixture_sha256':files['fixture.py'],'consumer_sha256':files['consumer.py'],'producer_sha256':files['toy_producer.py'],'sandbox_sha256':sandbox_sha}
            q=base.with_suffix('.native.json');no_overwrite(q,canonical(native));names.extend([stdout.name,stderr.name,q.name])
            row=observation(rc,ob,eb,want);rows.append(row)
            require(size_of_dir(out)<OUT_CAP-META_CAP,'output cap')
            require(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024<MEM,'child RSS cap')
        limits(start);ok=True
    except BaseException as e:
        failure=type(e).__name__+': '+str(e)[:200];raise
    finally:
        term={'schema':'native-contract-terminal-v2','scope':'TOY_ONLY','contract_sha256':contract_sha,'roles_sha256':roles_sha,'sandbox_sha256':sandbox_sha,'source_hashes':files,'input_bytes':n+sbytes,'observations':rows,'status':'OBSERVED_COMPLETE' if ok else 'HOLD','failure':failure,'start_ns':begin,'end_ns':time.monotonic_ns(),'epoch_start_ns':epoch,'epoch_end_ns':time.time_ns(),'self_RSS_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'child_RSS_KiB':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'AS':resource.getrlimit(resource.RLIMIT_AS)[0],'CPU':sorted(os.sched_getaffinity(0)),'no_target_scope':True}
        raw=canonical(term);require(size_of_dir(out)+len(raw)<OUT_CAP,'terminal cap');no_overwrite(out/'TERMINAL.json',raw)
    names.append('TERMINAL.json');manifest=evidence_manifest(out,names)
    require(size_of_dir(out)+len(manifest)<OUT_CAP,'manifest cap');no_overwrite(out/'NATIVE-FINAL.sha256',manifest)
    limits(start);print(json.dumps({'status':'OBSERVED_COMPLETE_NOT_VERIFIED','cases':len(rows),'terminal_sha256':sha(raw),'manifest_sha256':sha(manifest)},sort_keys=True))
def receipt_index(m,expected,inventory):
    require(m.endswith(b'\n') and b'\r' not in m,'manifest LF')
    idx={}
    for line in m.decode('ascii').removesuffix('\n').split('\n'):
        digest,path=line.split('  ',1);rel(path);require(hexsha(digest) and path not in idx and '/' not in path,'manifest digest/path');idx[path]=digest
    require(set(idx)==expected and list(idx)==sorted(idx) and inventory==expected|{'NATIVE-FINAL.sha256'},'exact manifest inventory/order')
    return idx
def complete_observations(recorded,derived):
    require(type(recorded) is list and recorded==derived,'terminal observed roster/order')
def verify_receipt(root,contract_sha,roles_sha,sandbox_sha,terminal_sha,manifest_sha):
    start=time.monotonic();limits(start)
    root,c,files,n=metadata(root,contract_sha,roles_sha);s,sbytes=sandbox(root,contract_sha,roles_sha,sandbox_sha)
    rd=Reader(root/'OUT');rd.total=n+sbytes
    m=rd.read('NATIVE-FINAL.sha256',META_CAP,manifest_sha)
    expected={'TERMINAL.json'}|{w['id']+ext for w in c['expected_cases'] for ext in ('.stdout','.stderr','.native.json')}
    idx=receipt_index(m,expected,{x.name for x in rd.root.iterdir()})
    require(idx['TERMINAL.json']==terminal_sha,'trusted terminal pin')
    term=strict(rd.read('TERMINAL.json',META_CAP,terminal_sha))
    keys={'schema','scope','contract_sha256','roles_sha256','sandbox_sha256','source_hashes','input_bytes','observations','status','failure','start_ns','end_ns','epoch_start_ns','epoch_end_ns','self_RSS_KiB','child_RSS_KiB','AS','CPU','no_target_scope'}
    require(type(term) is dict and set(term)==keys,'terminal schema')
    require(term['schema']=='native-contract-terminal-v2' and term['scope']=='TOY_ONLY' and term['contract_sha256']==contract_sha and term['roles_sha256']==roles_sha and term['sandbox_sha256']==sandbox_sha and term['source_hashes']==files and term['status']=='OBSERVED_COMPLETE' and term['failure'] is None and term['no_target_scope'] is True,'terminal scope/status')
    ints=('input_bytes','start_ns','end_ns','epoch_start_ns','epoch_end_ns','self_RSS_KiB','child_RSS_KiB','AS')
    require(all(type(term[k]) is int and term[k]>=0 for k in ints),'terminal types')
    require(term['input_bytes']==n+sbytes and term['start_ns']<term['end_ns']<term['start_ns']+HARD*10**9 and term['epoch_start_ns']<term['epoch_end_ns'] and term['epoch_end_ns']-term['epoch_start_ns']<HARD*10**9 and 0<term['AS']<=MEM and max(term['self_RSS_KiB'],term['child_RSS_KiB'])*1024<MEM and type(term['CPU']) is list and len(term['CPU'])==1 and type(term['CPU'][0]) is int and term['CPU'][0]>=0,'terminal resource/clock')
    rows=[];last=term['start_ns']
    nk={'schema','scope','case','argv','cwd','exit','stdout_sha256','stderr_sha256','stdout_bytes','stderr_bytes','start_ns','end_ns','fixture_sha256','consumer_sha256','producer_sha256','sandbox_sha256'}
    for w in c['expected_cases']:
        limits(start);tag=w['id'];j=tag+'.native.json';so=tag+'.stdout';se=tag+'.stderr'
        native=strict(rd.read(j,META_CAP,idx[j]))
        ob=rd.read(so,LOG_CAP,idx[so],allow_empty=True);eb=rd.read(se,LOG_CAP,idx[se],allow_empty=True)
        require(type(native) is dict and set(native)==nk,'native record schema')
        require(native['schema']=='native-observation-v2' and native['scope']=='TOY_ONLY' and native['case']==tag and native['argv']==runspec(s,tag) and native['cwd']==s['runtime_root'] and native['fixture_sha256']==files['fixture.py'] and native['consumer_sha256']==files['consumer.py'] and native['producer_sha256']==files['toy_producer.py'] and native['sandbox_sha256']==sandbox_sha,'native source/entry/args/scope')
        require(all(type(native[k]) is int for k in ('exit','stdout_bytes','stderr_bytes','start_ns','end_ns')) and native['stdout_bytes']==len(ob) and native['stderr_bytes']==len(eb) and native['stdout_sha256']==sha(ob) and native['stderr_sha256']==sha(eb),'native log hashes/bytes')
        require(last<=native['start_ns']<native['end_ns']<=term['end_ns'] and native['end_ns']-native['start_ns']<4*10**9,'native ordered clock')
        last=native['end_ns'];rows.append(observation(native['exit'],ob,eb,w))
    complete_observations(term['observations'],rows)
    require(rd.total<=TOTAL_CAP and size_of_dir(rd.root)<OUT_CAP,'receipt caps')
    limits(start);print(json.dumps({'status':'VERIFIED_METADATA_PASS','cases':len(rows),'terminal_sha256':terminal_sha,'manifest_sha256':manifest_sha,'sandbox_sha256':sandbox_sha},sort_keys=True))
def main():
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);p.add_argument('--contract-sha',required=True);p.add_argument('--roles-sha',required=True);p.add_argument('--sandbox-sha');p.add_argument('--terminal-sha');p.add_argument('--manifest-sha')
    g=p.add_mutually_exclusive_group(required=True);g.add_argument('--check-only',action='store_true');g.add_argument('--run',action='store_true');g.add_argument('--verify-receipt',action='store_true');a=p.parse_args()
    if a.check_only:
        require(a.sandbox_sha is a.terminal_sha is a.manifest_sha is None,'static no receipt pins')
        start=time.monotonic();limits(start);_,c,files,n=metadata(a.root,a.contract_sha,a.roles_sha);limits(start);print(json.dumps({'status':'STATIC_ONLY','cases':len(c['expected_cases']),'files':files,'opened_bytes':n},sort_keys=True));return
    require(hexsha(a.sandbox_sha),'trusted external sandbox evidence pin')
    if a.run:
        require(a.terminal_sha is a.manifest_sha is None,'run no future receipt pins');run(a.root,a.contract_sha,a.roles_sha,a.sandbox_sha)
    else:
        require(hexsha(a.terminal_sha) and hexsha(a.manifest_sha),'trusted received manifest/terminal pins');verify_receipt(a.root,a.contract_sha,a.roles_sha,a.sandbox_sha,a.terminal_sha,a.manifest_sha)
if __name__=='__main__':main()
