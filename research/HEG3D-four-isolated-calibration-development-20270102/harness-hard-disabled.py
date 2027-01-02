#!/usr/bin/env python3
"""Exact isolated HEG4 development driver. No target entry point."""
import argparse,ast,builtins,collections,hashlib,itertools,json,math,os,re,resource,stat,symtable,sys,time
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
from types import SimpleNamespace,MappingProxyType

ENABLED=False
SCOPE='HEG3D-four-isolated-calibration-shadow-development'
STATUS='ROOT-AUTHORIZED-SYNTHETIC-CONTROLS-ONLY'
BINDING='f383d8f6c148fd397c78a6e08f02c368ce4f912788d71502c5ab485d26e87c38'
FIXTURE_MANIFEST='132e65efbff54d6596bb8948d1feccf6f9038ef5ccdbd69135ab7582d314ff06'
SOURCE={'A':'36c10ee57f00932f91064f631d97f662975132356285110a3465aab05c84735b','B':'d05105f1b267ce29a14bb9e293a4057f8fa2c0ee72e5c6d09e909d4fb2c88ae2'}
COMMON_NAMES={'production-inert.py','harness.py','EXTRACTION-BINDING.json','DESIGN.md','REVIEW.md','CLAIM.md','POSTCLAIM-AUDIT.json','SOURCE-REVIEW.md','OWNERSHIP.json'}
CLKS=('start_ns','start_mono_ns','hard_ns','hard_mono_ns','combined_start_ns','combined_start_mono_ns','combined_hard_ns','combined_hard_mono_ns')
MEM=256<<20;SCR=32<<20;EVID=28<<20;FREE=64<<20;NS=10**9
def need(c,msg):
 if not c:raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def canon(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def pairs(s):
 d={}
 for k,v in s:need(k not in d,'duplicate JSON');d[k]=v
 return d
def parse(b):return json.loads(b,object_pairs_hook=pairs,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('nonfinite')))
def hx(x,n=64):return type(x)is str and re.fullmatch('[0-9a-f]{'+str(n)+'}',x)is not None
def read_role(fd,n):
 need(type(n)is str and re.fullmatch('[A-Za-z0-9][A-Za-z0-9._-]*',n)is not None,'role grammar')
 a=os.stat(n,dir_fd=fd,follow_symlinks=False);need(stat.S_ISREG(a.st_mode) and a.st_nlink==1 and 0<=a.st_size<SCR,'regular role')
 f=os.open(n,os.O_RDONLY|os.O_NOFOLLOW,dir_fd=fd)
 try:
  z=os.fstat(f);need((a.st_dev,a.st_ino,a.st_size)==(z.st_dev,z.st_ino,z.st_size),'role identity')
  with os.fdopen(f,'rb',closefd=False) as q:b=q.read(a.st_size+1)
  w=os.fstat(f);need(len(b)==a.st_size and (w.st_dev,w.st_ino,w.st_size,w.st_mode,w.st_nlink,w.st_mtime_ns,w.st_ctime_ns)==(z.st_dev,z.st_ino,z.st_size,z.st_mode,z.st_nlink,z.st_mtime_ns,z.st_ctime_ns),'role changed')
 finally:os.close(f)
 return b
def role_set(fd):return set(os.listdir(fd))
def guard(a,fd,extra=0):
 w,m=time.time_ns(),time.monotonic_ns()
 for now,start,hard,cs,ch in ((w,'start_ns','hard_ns','combined_start_ns','combined_hard_ns'),(m,'start_mono_ns','hard_mono_ns','combined_start_mono_ns','combined_hard_mono_ns')):
  need(a[cs]<=a[start]<=now<a[hard]<=a[ch],'development deadline')
 need(os.sched_getaffinity(0)=={a['cpu']} and resource.getrlimit(resource.RLIMIT_AS)==(MEM,MEM) and resource.getrlimit(resource.RLIMIT_FSIZE)==(SCR,SCR),'inherited caps')
 cpu=resource.getrlimit(resource.RLIMIT_CPU);need(0<cpu[0]<=cpu[1]<=60,'inherited CPU cap')
 need(0<resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024<=MEM,'RSS cap')
 total=0
 for n in role_set(fd):
  z=os.stat(n,dir_fd=fd,follow_symlinks=False);need(stat.S_ISREG(z.st_mode) and z.st_nlink==1,'stage custody');total+=z.st_size
 v=os.fstatvfs(fd);need(total+extra<EVID<SCR and v.f_bavail*v.f_frsize>=FREE+extra,'stage capacity')
def definition_body(lines,n):
 first=min([n.lineno]+[d.lineno for d in n.decorator_list])-1
 return ''.join(lines[first:n.end_lineno-1])+lines[n.end_lineno-1][:n.end_col_offset]
def facade(module,names):
 return SimpleNamespace(**{n:getattr(module,n) for n in names})
def reader(data):
 seen={};blocked=[]
 def read(n):
  if type(n)is not str or n not in data:
   blocked.append('DENIED-ROLE');raise ValueError('DEVELOPMENT_READ_DENIED')
  seen[n]=seen.get(n,0)+1
  return data[n]
 def deny_disk(*args,**kwargs):
  blocked.append('DENIED-DISK');raise ValueError('DEVELOPMENT_DISK_DENIED')
 return read,deny_disk,seen,blocked
def expect(fn,reason):
 try:fn()
 except ValueError as e:need(str(e)==reason,'DEVELOPMENT_WRONG_REASON')
 else:raise ValueError('DEVELOPMENT_MUTANT_ACCEPTED')
def extraction(raw,d,roles,l,read,deny_disk):
 text=raw.decode('utf-8');t=ast.parse(text);lines=text.splitlines(keepends=True)
 fs={n.name:n for n in t.body if isinstance(n,ast.FunctionDef)}
 ass={v.id:n for n in t.body if isinstance(n,ast.Assign) for v in n.targets if isinstance(v,ast.Name)}
 need(len(d['functions'])==(86 if l=='A' else 88) and len(d['constants'])==(21 if l=='A' else 20),'extraction census')
 need(d['local_callable_shadow_calls']==[] and d['deny']==['read'],'extraction closure')
 refs=set();selected=[];tab=symtable.symtable(text,l,'exec')
 for name,s in d['functions'].items():
  n=fs[name];first=min([n.lineno]+[z.lineno for z in n.decorator_list])
  need(s=={'sha256':sha(definition_body(lines,n).encode()),'line':first,'end_line':n.end_lineno},'function segment')
  need(not any(isinstance(z,(ast.Import,ast.ImportFrom,ast.Global,ast.Nonlocal)) for z in ast.walk(n)),'embedded scope statement')
  need(not any(isinstance(z,ast.Attribute) and z.attr.startswith('__') for z in ast.walk(n)),'dunder attribute')
  qs=[q for q in tab.get_children() if q.get_name()==name and q.get_lineno()==n.lineno];need(len(qs)==1,'function symbol table')
  while qs:
   q=qs.pop();refs.update(v.get_name() for v in q.get_symbols() if v.is_global() and v.is_referenced());qs.extend(q.get_children())
  refs.update(z.id for x in n.decorator_list for z in ast.walk(x) if isinstance(z,ast.Name));selected.append(n)
 # Verify constant segment identities. Original same-line multi-name assignments remain exact.
 consts={}
 for name,s in d['constants'].items():
  n=ass[name];seg=ast.get_source_segment(text,n)
  need(s['line']==n.lineno and s['sha256']==sha(seg.encode()) and s['source']==(None if name=='PINS' else seg),'constant segment')
  if name=='PINS':
   q=ast.literal_eval(n.value);proj={k:q[k] for k in roles}
   need(proj==d['pins_projection']=={k:v['sha256'] for k,v in roles.items()},'projected pins')
   n=ast.copy_location(ast.Assign(targets=[ast.Name(id='PINS',ctx=ast.Store())],value=ast.Dict(keys=[ast.Constant(k) for k in proj],values=[ast.Constant(v) for v in proj.values()])),n)
  consts[(n.lineno,n.col_offset)]=n
 # A does not select PINS, but every actual source role must still match original literal.
 q=ast.literal_eval(ass['PINS'].value);need({k:q[k] for k in roles}=={k:v['sha256'] for k,v in roles.items()},'inert role pins')
 selected+=list(consts.values())
 external=refs-set(d['functions'])-set(d['constants'])-set(d['builtins'])
 want=set(d['module_and_symbol_bindings'])|{'read'}|({'shutil'} if l=='A' else set())
 need(external==want,'symbol closure')
 bnames=set(d['builtins'])
 need(bnames<={'ValueError','all','any','bool','bytes','dict','enumerate','int','iter','len','list','map','max','min','next','range','set','sorted','str','sum','tuple','type','zip','abs','divmod','reversed'},'builtin scope')
 bindings={'F':F,'Decimal':Decimal,'hashlib':facade(hashlib,('sha1','sha256')),'itertools':facade(itertools,('combinations','product') if l=='A' else ('product',)),'json':facade(json,('loads','dumps')),'re':facade(re,('fullmatch',))}
 if l=='A':bindings.update(Counter=collections.Counter,math=facade(math,('factorial','isqrt')),shutil=SimpleNamespace(disk_usage=deny_disk))
 else:bindings['collections']=SimpleNamespace(Counter=collections.Counter)
 g={'__builtins__':{k:getattr(builtins,k) for k in bnames},'read':read,**bindings}
 # Trusted compilation of ONLY immutable selected AST nodes in original line/column order.
 # No source file import and no archival Python source execution.
 module=ast.Module(body=sorted(selected,key=lambda n:(n.lineno,n.col_offset)),type_ignores=[])
 exec(compile(ast.fix_missing_locations(module),'<reviewed-isolated-'+l+'>','exec'),g,g)
 need(set(g)=={'__builtins__','read'}|set(bindings)|set(d['functions'])|set(d['constants']),'defined symbols')
 return g
def main():
 need(ENABLED,'HARD DISABLED')
 ap=argparse.ArgumentParser();ap.add_argument('--auth-sha',required=True);ap.add_argument('--prelock-sha',required=True);ap.add_argument('--root-sentinel',required=True);arg=ap.parse_args()
 need(arg.root_sentinel==STATUS and hx(arg.auth_sha) and hx(arg.prelock_sha) and sys.flags.isolated and sys.dont_write_bytecode,'root sentinel')
 fd=os.open('.',os.O_RDONLY|os.O_DIRECTORY|os.O_NOFOLLOW)
 try:
  a_raw=read_role(fd,'AUTH.json');pre=read_role(fd,'PRELOCK.sha256');need(sha(a_raw)==arg.auth_sha and sha(pre)==arg.prelock_sha,'root pins')
  a=parse(a_raw);need(canon(a)==a_raw,'canonical auth')
  common={'claim_commit','claim_git','audit','lane','attempt','cpu','source_sha','driver_sha','extraction_binding_sha','fixture_manifest_sha','source_review_sha','ownership_sha','prelock_sha','prior_failure_sha','correction_review_sha','status'}
  need(set(a)==common|set(CLKS) and a['status']==STATUS and type(a['lane'])is str and a['lane'] in SOURCE and type(a['attempt'])is int and a['attempt']==1,'first attempt only')
  l=a['lane'];need(a['cpu']==(3 if l=='A' else 4) and type(a['cpu'])is int and a['source_sha']==SOURCE[l] and a['extraction_binding_sha']==BINDING and a['fixture_manifest_sha']==FIXTURE_MANIFEST and a['prelock_sha']==arg.prelock_sha,'authority scope')
  need(a['prior_failure_sha'] is None and a['correction_review_sha'] is None,'first attempt identity')
  for k in ('claim_commit','claim_git'):need(hx(a[k],40),'claim identity')
  for k in ('audit','driver_sha','source_review_sha','ownership_sha'):need(hx(a[k]),'authority digest')
  need(all(type(a[k])is int and a[k]>0 for k in CLKS),'clock types')
  need(a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==60*NS and a['combined_hard_ns']-a['combined_start_ns']==a['combined_hard_mono_ns']-a['combined_start_mono_ns']==240*NS,'clock lengths')
  stage='HEG3D-four-isolated-development-Lane'+l+'-attempt1-20270102';need(Path.cwd()==Path('/tmp')/stage,'stage exact')
  meta=read_role(fd,'EXTRACTION-BINDING.json');need(sha(meta)==BINDING,'metadata identity');m=parse(meta);roles=m['fixture_archive_roles']
  need(m['status']=='STATIC-SOURCE-ONLY' and m['control_count']==62 and m['fixture_manifest_sha256']==FIXTURE_MANIFEST and set(m['lanes'])=={'A','B'} and len(roles)==26 and sum(v['bytes'] for v in roles.values())==391467,'metadata census')
  static=set(roles)|COMMON_NAMES;need(len(static)==35 and role_set(fd)==static|{'AUTH.json','PRELOCK.sha256'},'entry role closure')
  manifest=''.join(roles[k]['sha256']+'  '+k+'\n' for k in sorted(roles)).encode();need(sha(manifest)==FIXTURE_MANIFEST,'fixture manifest')
  entries={}
  for line in pre.decode('ascii').splitlines():
   h,n=line.split('  ');need(hx(h) and n in static and n not in entries,'prelock row');entries[n]=h
  need(set(entries)==static and pre==''.join(entries[n]+'  '+n+'\n' for n in sorted(entries)).encode(),'prelock closure')
  data={}
  for n in sorted(static):
   b=read_role(fd,n);need(sha(b)==entries[n],'prelock digest')
   if n in roles:need(len(b)==roles[n]['bytes'] and sha(b)==roles[n]['sha256'],'fixture/archive identity')
   data[n]=b
  for k,n in [('source_sha','production-inert.py'),('driver_sha','harness.py'),('source_review_sha','SOURCE-REVIEW.md'),('ownership_sha','OWNERSHIP.json'),('audit','POSTCLAIM-AUDIT.json')]:need(sha(data[n])==a[k],'authority file pin')
  need(git(data['CLAIM.md'])==a['claim_git'],'claim Git')
  own=parse(data['OWNERSHIP.json']);want={k:a[k] for k in ('claim_commit','claim_git','audit','lane','attempt','cpu','source_sha','driver_sha','extraction_binding_sha','fixture_manifest_sha','source_review_sha')};want.update(scope=SCOPE,stage=stage)
  need(own==want and canon(own)==data['OWNERSHIP.json'],'ownership')
  guard(a,fd)
  # No entire source/registry passed into the scientific namespace.
  fixture=MappingProxyType({n:data[n] for n in roles})
  cal=parse(fixture['CALIBRATION-PINS.json'])['roles'];need(len(cal)==18 and set(cal)<=set(fixture),'historical roles')
  for n,v in cal.items():need(len(fixture[n])==v['bytes'] and sha(fixture[n])==v['sha256'] and git(fixture[n])==v['git'],'historical member')
  for k in ('SC','FCC'):need(fixture['GAMMA-SYNTH-'+k+'-main.json']==fixture['GAMMA-SYNTH-'+k+'-pin.json'],'synthetic twins')
  # Real deny-latch controls, separate from the never-denied scientific reader.
  test,td,ts,tb=reader(fixture);need(test('CONTROLS.json')==fixture['CONTROLS.json'],'read positive')
  for name in ('SOURCE-0-main.json','ROSTER.json','CURRENT-UPPER.md','../CONTROLS.json','/tmp/CONTROLS.json'):expect(lambda:test(name),'DEVELOPMENT_READ_DENIED')
  expect(lambda:td('.'),'DEVELOPMENT_DISK_DENIED');need(len(tb)==6,'deny latch')
  expect(lambda:expect(lambda:need(False,'ACTUAL_REASON'),'WRONG_REASON'),'DEVELOPMENT_WRONG_REASON')
  read,deny,seen,blocked=reader(fixture)
  g=extraction(data['production-inert.py'],m['lanes'][l],roles,l,read,deny);guard(a,fd)
  if l=='A':details,cals=g['controls']();guard(a,fd)
  recs=[]
  for i in range(2):
   guard(a,fd);b,p,r=g['toy'](i);g['source'](b,p,r,True);v=g['row'](r)
   need(v['N']==240 and v['N_up']==v['N_dn']==120 and v['id']==r['id'] and v['status']=='PASS','synthetic shape')
   need(v['proof']['pair_count']==2*120*119//2,'synthetic pair count')
   recs.append({'index':i,'source_sha':sha(b),'source_bytes':len(b),'pin_sha':sha(p),'roster':r,'row':v})
  if l=='A':
   q=next(x for x in details if x['name']=='DILATION')
   need(q=={'name':'DILATION','status':'PENDING','subchecks':[]},'deferred DILATION')
   for i,v in enumerate(recs):
    p=v['row']['proof'];lo,hi=g['raw_interval'](p['direct_interval']);a1,b1=g['raw_interval'](p['dilation_interval']);need(max(lo,a1)<=min(hi,b1),'DILATION')
    q['subchecks'].append(dict(name=('SC','FCC')[i]+' full measured direct/scaled overlap',status='ACCEPT',reason='ACCEPT'))
   q['status']='PASS';g['control_detail'](details)
  else:
   names,details,cals=g['controls']([v['row'] for v in recs]);need(names==g['CONTROL_NAMES'],'control roster')
  pinned=parse(read('CONTROLS.json'))['controls']
  need([v['name'] for v in details]==[v['name'] for v in pinned]==g['CONTROL_NAMES'] and len(details)==62 and len(cals)==2,'complete controls')
  for v in details:
   need(set(v)=={'name','status','subchecks'} and v['status']=='PASS' and v['subchecks'] and all(set(x)=={'name','status','reason'} and x['status'] in ('ACCEPT','REJECT') and type(x['reason'])is str and x['reason'] for x in v['subchecks']),'control detail')
  recs[0]['row']['proof']['generic_control_records']=details;recs[0]['row']['proof']['calibrations']=cals
  for v in recs:
   raw=canon(v['row']);need(len(raw)<=131072,'row cap');v['row_bytes']=len(raw);v['row_sha']=sha(raw)
  need(not blocked,'scientific deny latch');guard(a,fd)
  out={'status':'PASS','scope':SCOPE,'claim_commit':a['claim_commit'],'audit':a['audit'],'lane':l,'attempt':a['attempt'],'source_sha':a['source_sha'],'driver_sha':a['driver_sha'],'extraction_binding_sha':BINDING,'fixture_manifest_sha':FIXTURE_MANIFEST,'auth_sha':arg.auth_sha,'prelock_sha':arg.prelock_sha,'clocks':{k:a[k] for k in CLKS},'fixture_reads':seen,'deny_latch_controls':{'denied_count':len(tb),'wrong_reason_rejected':True,'science_denied_count':len(blocked)},'records':recs,'elapsed_ns':time.monotonic_ns()-a['start_mono_ns']}
  raw=canon(out);guard(a,fd,len(raw));need(role_set(fd)==static|{'AUTH.json','PRELOCK.sha256'},'prewrite closure')
  f=os.open('CONTROL-RESULT.json',os.O_WRONLY|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW,0o600,dir_fd=fd)
  with os.fdopen(f,'wb') as q:q.write(raw);q.flush();os.fsync(q.fileno())
  need(read_role(fd,'CONTROL-RESULT.json')==raw and role_set(fd)==static|{'AUTH.json','PRELOCK.sha256','CONTROL-RESULT.json'},'terminal closure');guard(a,fd)
 finally:os.close(fd)

if __name__=='__main__':
 main()
