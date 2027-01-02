#!/usr/bin/env python3
"""Trusted eCEPP28 synthetic control-only extraction driver. Hard disabled."""
import argparse,ast,base64,builtins,collections,copy,functools,gzip,hashlib,io,itertools,json,math,os,re,resource,shutil,stat,struct,symtable,time
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from types import MappingProxyType,SimpleNamespace
ENABLED=False
BIND='a71cb748551f1760285a6439966e852a3826148f9e0fb2d0a9ea04a8f19e2fda'
FIX='ebf16c6b4317e61fbf8f74f30a8ab33aaf069443dc18636e58f28946140b88b1'
SOURCE={'A':'be0d1db0286da6cdedbbc05ad06737007288bde6f1fd2186a28eb6333691ec9b','B':'ecd8a5c244d913efff8bad2b03f545648c19eba6445ef07b85574ce043f0412f'}
CONTROL='cb9eb244f0f72ae281540ff5efda640fd2b498d98c92fd5fa0b819a0314dfdb1'
SCOPE='eCEPP28-isolated-development-synthetic-controls-only'
STATUS='ROOT-AUTHORIZED-SYNTHETIC-CONTROLS-ONLY'
AS=256<<20; SCR=32<<20; EVID=28<<20; FREE=64<<20; NS=10**9
CPU={'A':3,'B':4}
FIXROLES={'CONTROLS.json','FIXTURE-ARMOR.json','FIXTURE-MANIFEST.sha256','GENERIC-WRITER-PROXY.dat'}|{f'FIXTURE-{e}-{k}-{s}.{ext}' for e in ('X','Y') for k,ext in [('noCPP','json'),('CPP','json'),('PP','dat'),('CPP-CASINO','dat'),('CPP-MOLPRO','dat'),('AUTHOR','txt')] for s in ('main','pin')}
STATIC=FIXROLES|{'production-inert.py','harness.py','EXTRACTION-BINDING.json','DESIGN.md','REVIEW.md','CLAIM.md','POSTCLAIM-AUDIT.json','SOURCE-REVIEW.md','OWNERSHIP.json'}
ENTRY=STATIC|{'PRELOCK.sha256','AUTH.json'}
CLK=('start_ns','hard_ns','start_mono_ns','hard_mono_ns','aggregate_start_ns','aggregate_hard_ns','aggregate_start_mono_ns','aggregate_hard_mono_ns')
AUTH_FIELDS={'status','claim_commit','claim_git','audit','lane','attempt','cpu','source_sha','driver_sha','extraction_binding_sha','fixture_manifest_sha','source_review_sha','ownership_sha','prelock_sha','prior_failure_sha','correction_review_sha',*CLK}
OWN_FIELDS={'claim_commit','claim_git','audit','lane','attempt','cpu','scope','stage','source_sha','driver_sha','extraction_binding_sha','fixture_manifest_sha','source_review_sha','prior_failure_sha','correction_review_sha'}
MODULE_ATTRS={
 'A':{'hashlib':{'sha1','sha256'},'re':{'fullmatch'},'json':{'dumps','loads'},'math':{'factorial','isqrt','prod'},'struct':{'pack'}},
 'B':{'hashlib':{'sha1','sha256'},'re':{'fullmatch'},'json':{'dumps','loads'},'math':{'factorial'},'struct':{'pack'},'copy':{'deepcopy'}}}
ALL_ATTRS={
 'A':set('append clear decode denominator dumps encode endswith factorial from_bytes fullmatch get hexdigest isqrt items join loads numerator pack prod replace sha1 sha256 split splitlines startswith strip throw update values'.split()),
 'B':set('append bit_length clear count decode deepcopy denominator dumps encode endswith factorial from_bytes fullmatch get hexdigest items join loads numerator pack replace sha1 sha256 split splitlines startswith strip throw update zfill'.split())}
# Only these builtins are exposed to exact selected functions. No import lookup or open.
BUILTINS={
 'A':set('ValueError abs all any bool bytes dict enumerate float format int len list map max min next range reversed set sorted str sum tuple type zip'.split()),
 'B':set('ValueError abs all any bool dict enumerate float int len list map max min next range set sorted str sum tuple type zip'.split())}
DIRECT={'A':{'Decimal':Decimal,'F':Fraction,'lru_cache':functools.lru_cache},'B':{'Decimal':Decimal,'F':Fraction,'product':itertools.product,'combinations':itertools.combinations}}
MODULES={'hashlib':hashlib,'re':re,'json':json,'math':math,'struct':struct,'copy':copy}
DENY={'A':{'read','roster'},'B':{'read','fixed_ids'}}
FORBIDDEN_NAMES=set('__builtins__ __import__ __loader__ __spec__ __file__ __name__ open eval exec compile input print globals locals vars getattr setattr delattr dir help breakpoint memoryview object super classmethod staticmethod property os sys Path shutil socket subprocess importlib inspect pickle marshal ctypes builtins'.split())
FORBIDDEN_FN={'main','generic','target','physical_meta','write','write_bytes','guard','static','manifest','admission','roster','fixed_ids','read'}
# No selected program may contain imports, class definitions, scope declarations,
# attribute writes, or named expression side effects in module initialization.
BAD_AST=(ast.Import,ast.ImportFrom,ast.ClassDef,ast.Global,ast.Nonlocal,ast.AsyncFunctionDef,ast.Await,ast.Yield,ast.YieldFrom,ast.With,ast.AsyncWith,ast.AsyncFor)
AUTH=None
def need(x,why):
 if not x:raise ValueError(why)
def sha(b):return hashlib.sha256(b).hexdigest()
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def hexn(v,n=64):return type(v)is str and re.fullmatch('[0-9a-f]{'+str(n)+'}',v) is not None
def nodup(v):
 d={}
 for k,x in v:need(k not in d,'duplicate JSON');d[k]=x
 return d
def parse(b):return json.loads(b,object_pairs_hook=nodup,parse_constant=lambda _:(_ for _ in ()).throw(ValueError('nonfinite JSON')))
def brief(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def read_role(n):
 need(type(n)is str and re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9._-]*',n)is not None,'role grammar')
 p=Path(n);z=p.lstat()
 need(stat.S_ISREG(z.st_mode) and z.st_nlink==1 and z.st_size<SCR,'regular role')
 fd=os.open(p,os.O_RDONLY|os.O_NOFOLLOW)
 with os.fdopen(fd,'rb')as f:
  a=os.fstat(f.fileno());b=f.read();c=os.fstat(f.fileno())
 k=lambda x:(x.st_dev,x.st_ino,x.st_size,x.st_mtime_ns,x.st_ctime_ns)
 need(k(z)==k(a)==k(c)==k(p.lstat())and len(b)==z.st_size,'stable role')
 return b
def census():
 d={}
 for p in Path('.').iterdir():
  z=p.lstat();need(stat.S_ISREG(z.st_mode)and z.st_nlink==1,'regular stage role');d[p.name]=z.st_size
 return d
def roleclosure(want):need(set(census())==want,'role closure')
def manifest_bytes(d):return ''.join(d[k]+'  '+k+'\n'for k in sorted(d)).encode()
def manifest_check(raw,want):
 d={}
 for line in raw.decode('ascii').splitlines():
  q=re.fullmatch(r'([0-9a-f]{64})  ([A-Za-z0-9][A-Za-z0-9._-]*)',line)
  need(q is not None and q[2]not in d,'manifest grammar');d[q[2]]=q[1]
 need(set(d)==want and manifest_bytes(d)==raw,'manifest closure')
 return d
def live():
 a=AUTH;w=time.time_ns();m=time.monotonic_ns()
 need(a['start_ns']<=w<a['hard_ns']<=a['aggregate_hard_ns']and a['start_mono_ns']<=m<a['hard_mono_ns']<=a['aggregate_hard_mono_ns'],'live clock')
def guard(extra=0):
 live();a=AUTH;sz=sum(census().values())
 need(os.sched_getaffinity(0)=={a['cpu']}and resource.getrlimit(resource.RLIMIT_AS)==(AS,AS)and resource.getrlimit(resource.RLIMIT_FSIZE)==(SCR,SCR)and resource.getrlimit(resource.RLIMIT_CPU)==(60,60)and resource.getrlimit(resource.RLIMIT_CORE)==(0,0),'native resource caps')
 need(0<resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024<AS and 0<=extra and sz+extra<EVID and sz+extra<SCR and shutil.disk_usage('.').free>=FREE+extra,'live resource caps')
def authority(x):
 global AUTH
 need(len(FIXROLES)==28 and len(STATIC)==37 and len(ENTRY)==39,'static roles');roleclosure(ENTRY)
 need(x.auth=='AUTH.json'and x.prelock=='PRELOCK.sha256'and x.root_sentinel==STATUS and hexn(x.auth_sha)and hexn(x.prelock_sha),'root sentinel')
 raw=read_role(x.auth);need(sha(raw)==x.auth_sha,'auth sha');a=parse(raw)
 need(set(a)==AUTH_FIELDS and brief(a)==raw and a['status']==STATUS and a['lane']in CPU and type(a['attempt'])is int and a['attempt']in (1,2)and type(a['cpu'])is int and a['cpu']==CPU[a['lane']],'typed auth')
 need(all(hexn(a[k],40)for k in ('claim_commit','claim_git'))and all(hexn(a[k])for k in ('audit','source_sha','driver_sha','extraction_binding_sha','fixture_manifest_sha','source_review_sha','ownership_sha','prelock_sha')),'auth hashes')
 need((a['attempt']==1 and a['prior_failure_sha']is None and a['correction_review_sha']is None)or(a['attempt']==2 and hexn(a['prior_failure_sha'])and hexn(a['correction_review_sha'])),'attempt custody')
 need(all(type(a[k])is int for k in CLK),'clock types')
 for start,hard,cs,ch in [('start_ns','hard_ns','aggregate_start_ns','aggregate_hard_ns'),('start_mono_ns','hard_mono_ns','aggregate_start_mono_ns','aggregate_hard_mono_ns')]:
  need(a[hard]-a[start]==60*NS and a[ch]-a[cs]==240*NS and a[cs]<=a[start]<a[hard]<=a[ch],'original clocks')
 stage=f"eCEPP28-isolated-development-Lane{a['lane']}-attempt{a['attempt']}-20270102"
 need(Path.cwd().resolve()==Path('/tmp')/stage and Path(__file__).resolve()==Path.cwd()/'harness.py','exact stage')
 need(a['prelock_sha']==x.prelock_sha and a['source_sha']==SOURCE[a['lane']]and a['extraction_binding_sha']==BIND and a['fixture_manifest_sha']==FIX,'frozen authority pins')
 pre=read_role(x.prelock);need(sha(pre)==a['prelock_sha'],'prelock hash');m=manifest_check(pre,STATIC)
 need(all(sha(read_role(n))==h for n,h in m.items()),'prelock members')
 for k,n in [('audit','POSTCLAIM-AUDIT.json'),('source_sha','production-inert.py'),('driver_sha','harness.py'),('source_review_sha','SOURCE-REVIEW.md'),('ownership_sha','OWNERSHIP.json'),('extraction_binding_sha','EXTRACTION-BINDING.json')]:need(a[k]==m[n],'authority member')
 need(git(read_role('CLAIM.md'))==a['claim_git'],'claim literal Git')
 o=parse(read_role('OWNERSHIP.json'));need(set(o)==OWN_FIELDS and all(type(o[k])is type(a[k]) and o[k]==a[k] for k in OWN_FIELDS-{'scope','stage'})and o['scope']==SCOPE and o['stage']==stage,'ownership')
 AUTH=a;guard();return a,m
def inputs(m):
 meta=parse(read_role('EXTRACTION-BINDING.json'))
 need(set(meta)=={'status','fixture_manifest_sha256','fixture_roles','lanes','controls_sha256','control_count'} and meta['status']=='STATIC-SOURCE-ONLY' and meta['fixture_manifest_sha256']==FIX and meta['controls_sha256']==CONTROL and meta['control_count']==90,'binding schema')
 need(set(meta['fixture_roles'])==FIXROLES and set(meta['lanes'])=={'A','B'},'binding roles')
 raw={n:read_role(n) for n in sorted(FIXROLES)}
 for n,b in raw.items():need(meta['fixture_roles'][n]=={'sha256':sha(b),'bytes':len(b)} and m[n]==sha(b),'fixture binding')
 need(sha(manifest_bytes({n:sha(b)for n,b in raw.items()}))==FIX and sha(raw['CONTROLS.json'])==CONTROL,'exact fixture manifest')
 armor=parse(raw['FIXTURE-ARMOR.json']);need(armor['scope']=='eCEPP28-SYNTHETIC-ONLY','armor scope')
 verified=set()
 for n,v in armor['files'].items():
  need(n in raw and set(v)=={'bytes','git','gzip_b64','pin_role','sha256'},'armor role')
  z=gzip.decompress(base64.b64decode(v['gzip_b64'],validate=True));need(z==raw[n] and len(z)==v['bytes']and sha(z)==v['sha256']and git(z)==v['git'],'decoded armor')
  verified.add(n);p=v['pin_role']
  if p is not None:need(p in raw and raw[p]==z,'armor twin');verified.add(p)
 need(verified==FIXROLES-{'CONTROLS.json','FIXTURE-ARMOR.json','FIXTURE-MANIFEST.sha256'},'all armored data')
 fm=manifest_check(raw['FIXTURE-MANIFEST.sha256'],verified)
 need(all(sha(raw[n])==h for n,h in fm.items()),'literal fixture manifest')
 return meta,MappingProxyType(raw)
def mk_reader(raw):
 log=[]
 def denied(*args):
  log.append('DENIED_TARGET_OR_UNKNOWN');raise RuntimeError('SYNTHETIC_ONLY_DENY')
 def read(n):
  if type(n)is not str or n not in raw:return denied()
  return raw[n]
 return read,denied,log
def exact_segment(s,n):
 if isinstance(n,ast.FunctionDef):
  lines=s.splitlines(keepends=True);first=min([n.lineno]+[d.lineno for d in n.decorator_list])-1
  return ''.join(lines[first:n.end_lineno-1])+lines[n.end_lineno-1][:n.end_col_offset]
 return ast.get_source_segment(s,n)
def verify_ast(node,lane):
 for n in ast.walk(node):
  need(not isinstance(n,BAD_AST),'forbidden syntax')
  if isinstance(n,ast.Name):need(n.id not in FORBIDDEN_NAMES and not n.id.startswith('__'),'forbidden name')
  if isinstance(n,ast.Attribute):
   need(n.attr in ALL_ATTRS[lane] and isinstance(n.ctx,ast.Load),'forbidden attribute')
   if isinstance(n.value,ast.Name)and n.value.id in MODULE_ATTRS[lane]:need(n.attr in MODULE_ATTRS[lane][n.value.id],'module attribute')
def closure(s,tree,lane):
 funcs={n.name:n for n in tree.body if isinstance(n,ast.FunctionDef)}
 st=symtable.symtable(s,'production-inert.py','exec')
 refs={}
 for table in st.get_children():
  if table.get_name()not in funcs:continue
  names=set()
  def visit(t):
   names.update(x.get_name()for x in t.get_symbols()if x.is_referenced()and x.is_global())
   for q in t.get_children():visit(q)
  visit(table)
  for d in funcs[table.get_name()].decorator_list:names.update(x.id for x in ast.walk(d)if isinstance(x,ast.Name))
  refs[table.get_name()]=names
 found=set();external=set();todo=['controls'];deny=DENY[lane]
 while todo:
  n=todo.pop()
  if n in found or n in deny:continue
  need(n in funcs and n not in FORBIDDEN_FN,'forbidden dependency')
  found.add(n);todo.extend(x for x in refs[n]if x in funcs);external.update(refs[n]-funcs.keys())
 assigns={}
 for n in tree.body:
  if isinstance(n,ast.Assign):
   for k in n.targets:
    if isinstance(k,ast.Name):assigns[k.id]=n
 constants={};ex=set(external);todo=list(external&assigns.keys())
 while todo:
  k=todo.pop()
  if k in constants:continue
  n=assigns[k];constants[k]=n
  v={x.id for x in ast.walk(n.value)if isinstance(x,ast.Name)}
  ex.update(v);todo.extend(v&assigns.keys())
 return funcs,found,constants,ex,sorted(set().union(*(refs[n]for n in found))&deny)
def extract(meta,raw,lane):
 source=read_role('production-inert.py');m=meta['lanes'][lane]
 need(sha(source)==SOURCE[lane]==m['source_sha256']and len(source)==m['source_bytes'],'inert source')
 s=source.decode('utf-8');tree=ast.parse(s);funcs,found,constants,ex,deny=closure(s,tree,lane)
 need(found==set(m['function_segments']) and set(constants)==set(m['constant_segments'])and deny==m['denied_global_names'],'exact dependency closure')
 need(set(m['builtin_names'])==BUILTINS[lane]and set(m['global_import_names'])==set(DIRECT[lane])|set(MODULE_ATTRS[lane]),'binding symbols')
 need(ex-set(constants)==BUILTINS[lane]|set(DIRECT[lane])|set(MODULE_ATTRS[lane]),'recomputed global symbols')
 selected=[]
 for n in sorted(found):
  q=funcs[n];seg=exact_segment(s,q);z=m['function_segments'][n]
  need(sha(seg.encode())==z['sha256'] and min([q.lineno]+[d.lineno for d in q.decorator_list])==z['start_line']and q.end_lineno==z['end_line'],'source segment')
  verify_ast(q,lane)
  need(not q.decorator_list or lane=='A' and all(isinstance(d,ast.Call)and isinstance(d.func,ast.Name)and d.func.id=='lru_cache' and len(d.args)==0 and len(d.keywords)==1 and d.keywords[0].arg=='maxsize'and isinstance(d.keywords[0].value,ast.Constant)and type(d.keywords[0].value.value)is int and d.keywords[0].value.value==1 for d in q.decorator_list),'decorator closure')
  selected.append(((q.lineno,q.col_offset),q))
 for n,q in constants.items():
  z=m['constant_segments'][n];seg=exact_segment(s,q)
  need(sha(seg.encode())==z['sha256']and q.lineno==z['line']and len(q.targets)==1 and q.targets[0].id==n,'constant segment')
  if n=='PINS':
   need(lane=='B'and z['source']is None,'project only B fixture pins')
   p={k:sha(v)for k,v in raw.items()}
   full=ast.literal_eval(q.value);need(p==m['synthetic_pins_projection']and all(full[k]==v for k,v in p.items()),'fixture pins projection')
   qq=ast.Assign(targets=[ast.Name(id=n,ctx=ast.Store())],value=ast.Dict(keys=[ast.Constant(k)for k in sorted(p)],values=[ast.Constant(p[k])for k in sorted(p)]))
   q=ast.copy_location(qq,q)
  else:
   need(z['source']==seg,'constant source')
   verify_ast(q,lane)
   for c in ast.walk(q.value):
    if isinstance(c,ast.Call):need(isinstance(c.func,ast.Name)and c.func.id=='F','constant side effect')
  selected.append(((q.lineno,q.col_offset),q))
 body=[q for _,q in sorted(selected,key=lambda z:z[0])]
 need(len(body)==len(found)+len(constants),'exact extraction size')
 program=ast.fix_missing_locations(ast.Module(body=body,type_ignores=[]))
 rendered=ast.unparse(program).encode()+b'\n'
 # Hashes bind selected original segments and exact generated AST. Caller stores
 # original program and selected binding in already frozen native stage.
 return program,sha(rendered),sha(ast.dump(program,include_attributes=False).encode()),len(found),len(constants)
def runtime(raw,lane):
 read,deny,latch=mk_reader(raw)
 mods={}
 for n,attrs in MODULE_ATTRS[lane].items():
  vals={k:getattr(MODULES[n],k) for k in attrs}
  if n=='struct':
   def pack(fmt,v):need(fmt=='>d' and type(v)is float,'struct literal');return struct.pack(fmt,v)
   vals={'pack':pack}
  mods[n]=SimpleNamespace(**vals)
 symbols={'__builtins__':{k:getattr(builtins,k)for k in BUILTINS[lane]},**DIRECT[lane],**mods,'read':read}
 for n in DENY[lane]-{'read'}:symbols[n]=deny
 return symbols,latch
def validate_records(names,records,spec,lane):
 need(type(records)is list and len(records)==len(spec)==90 and list(names)==[v['name']for v in spec]==[v['name']for v in records],'control roster')
 for i,(a,b)in enumerate(zip(records,spec),1):
  want=b['expected'];seen=a['subchecks']
  need(set(a)=={'name','expected','actual','status','subchecks'} and a['expected']==a['actual']==want and a['status']=='PASS'and type(seen)is list and all(type(v)is str for v in seen),'control receipt')
  if want=='ACCEPT':need(seen==([]if lane=='A'else ['ACCEPT']),'positive control')
  else:
   need(set(want.split('/'))<=set(seen)and (set(seen)<=set(want.split('/'))or a['name']=='PAIR_SOURCE_VARIANT'and set(seen)=={'PAIR_SOURCE_MATCH','SOURCE_VARIANT'}),'actual reason')
  if i==57:need(a['name']=='ALL_18_SIGNED_TERMS'and seen==['CHANNEL_CENSUS']*4,'all omission controls')
  if i==59:need(a['name']=='COMMON_LOCAL_NOT_LAST'and seen==['CHANNEL_GRAMMAR']*2,'both header controls')
def anti_checks(raw,names,records,spec,lane):
 # Test deny separately with freshly isolated map/latch, not production latch.
 r,d,log=mk_reader(raw);need(r('CONTROLS.json')==raw['CONTROLS.json'],'anti valid read')
 try:r('ROSTER.json')
 except RuntimeError as e:need(str(e)=='SYNTHETIC_ONLY_DENY'and len(log)==1,'anti deny')
 else:raise ValueError('unknown role accepted')
 # Deliberately wrong actual evidence reason must be rejected by same validator.
 bad=copy.deepcopy(records);bad[58]['subchecks'][0]='WRONG_REASON'
 try:validate_records(names,bad,spec,lane)
 except ValueError:pass
 else:raise ValueError('wrong reason accepted')
 return {'unknown_role':'REJECT','wrong_reason':'REJECT'}
def write_result(v):
 b=brief(v);guard(len(b))
 with open('CONTROL-RESULT.json','xb')as f:need(f.write(b)==len(b),'write');f.flush();os.fsync(f.fileno())
 need(read_role('CONTROL-RESULT.json')==b,'readback');guard()
def main():
 need(ENABLED,'hard disabled')
 p=argparse.ArgumentParser()
 for k in ('auth','auth-sha','prelock','prelock-sha','root-sentinel'):p.add_argument('--'+k,required=True)
 x=p.parse_args();a,m=authority(x);meta,raw=inputs(m);lane=a['lane']
 program,source_hash,ast_hash,fn,cn=extract(meta,raw,lane);guard()
 # The selected AST is only compiled/executed after true root authority,
 # exact source/segment/fixture checks and runtime caps. Never import checker.
 symbols,latch=runtime(raw,lane)
 exec(compile(program,'<authenticated-synthetic-extraction>','exec'),symbols,symbols)
 need(not latch,'denied path in initialization')
 names,records=symbols['controls']();need(not latch,'denied path during controls')
 spec=parse(raw['CONTROLS.json'])['controls'];validate_records(names,records,spec,lane)
 anti=anti_checks(raw,names,records,spec,lane);guard();need(not latch,'denied path')
 # Rehash all static entry members before output; no checker changes role bytes.
 roleclosure(ENTRY);need(all(sha(read_role(n))==h for n,h in m.items()) and sha(read_role('AUTH.json'))==x.auth_sha and sha(read_role('PRELOCK.sha256'))==x.prelock_sha,'unchanged custody')
 out=dict(status='PASS',scope=SCOPE,lane=lane,attempt=a['attempt'],claim_commit=a['claim_commit'],audit=a['audit'],source_sha=a['source_sha'],driver_sha=a['driver_sha'],extraction_binding_sha=BIND,fixture_manifest_sha=FIX,prelock_sha=x.prelock_sha,authorization_sha=x.auth_sha,extracted_source_sha=source_hash,extracted_ast_sha=ast_hash,function_count=fn,constant_count=cn,control_count=90,controls=records,anti_checks=anti,forbidden_access_count=len(latch),elapsed_ns=max(time.time_ns()-a['start_ns'],time.monotonic_ns()-a['start_mono_ns']))
 write_result(out);roleclosure(ENTRY|{'CONTROL-RESULT.json'})
if __name__=='__main__':
 raise RuntimeError('HARD DISABLED: eCEPP28 isolated development trusted driver pending independent static review and root sole release')
