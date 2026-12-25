from pathlib import Path
import json,sys,types
def alt(name):
 s=Path(name+'.py').read_text()
 s=s.replace('nstate=np.array([i for i in range(1<<(2*N))if i.bit_count()==N],dtype=np.int32)','nstate=np.array([i for i in reversed(range(1<<(2*N)))if i.bit_count()==N],dtype=np.int32)')
 s=s.replace('states=np.array([i for i in range(1<<M) if i.bit_count()==M//2],dtype=np.int32)','states=np.array([i for i in reversed(range(1<<M)) if i.bit_count()==M//2],dtype=np.int32)')
 s=s.replace('2*((s>>i)&1)-1','1-2*((s>>i)&1)').replace('2*((states>>i)&1)-1','1-2*((states>>i)&1)')
 s=s.replace('return compress(s,1-2*f,m)+compress(dest,2*f,m)','return compress(s,(1-2*((s>>i)&1))*(1-2*((s>>j)&1)),m)+compress(s^((1<<i)|(1<<j)),1-(1-2*((s>>i)&1))*(1-2*((s>>j)&1)),m)')
 s=s.replace('return compress(states,1-2*f,m)+compress(states^(f*((1<<i)|(1<<j))),2*f,m)','return compress(states,(1-2*((states>>i)&1))*(1-2*((states>>j)&1)),m)+compress(states^((1<<i)|(1<<j)),1-(1-2*((states>>i)&1))*(1-2*((states>>j)&1)),m)')
 m=types.ModuleType(name);exec(compile(s,name+'.py','exec'),m.__dict__);sys.modules[name]=m
alt('twocopy_basis');alt('threecopy_basis')
def comparison(p,c,*a,**kw):
 old=json.loads(p.read_text());new=json.loads(c);assert len(old)==len(new)==11
 for x,y in zip(old,new):
  assert all(x[k]==y[k]for k in x if k not in ['bits','margin']);assert y['margin']>0
 print('PASS all11 alternate reversed two/three copy sectors minimum',min(x['margin']for x in new))
Path.write_text=comparison
exec(compile(Path('verify.py').read_text(),'verify.py','exec'))
