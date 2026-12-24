"""Self-contained compact ext36 exact lower + unchanged own exact Slater upper."""
from pathlib import Path
import ast,json,lzma,base64,re
p=Path(__file__).resolve().parent
orig=(p/'../lts_hubbard_comp346726/run.py').read_text()
lower=orig[orig.index('class Lattice:'):orig.index('# ---------------------------------------------------------------- data and main program')]
# numerical run is unused by projection repair; omit to save the 500k byte budget
i=lower.index('    def run(s, iterations,');j=lower.index('    def certificate(s,',i);lower=lower[:i]+lower[j:]
i=lower.index('def lower(L, U, N, extra, iterations');lower=lower[:i]
torus=orig[orig.index('def torus('):orig.index('def hopping(')]
ex=(p/'exact_finite.py').read_text()
ex=ex[ex.index('import numpy as np, math, time, json, resource'):ex.index("if __name__=='__main__':")]
ex=ex.replace(" print('dimensions',R.mx,R.nz,len(R.f),R.no,flush=True)\n",'').replace(" print('main',float(main),'resX',float(resX),'resZ',float(resZ),'PSD loss',float(loss),'lower',float(lo),flush=True)\n",'').replace(" Path(output).write_text(json.dumps(out,indent=2));return lo",' return lo')
upper=(p/'../lts_hubbard_upper2/run_bilinear.py').read_text().split('if __name__==')[0]
tree=ast.parse(upper);data={}
for node in tree.body:
 if isinstance(node,ast.Assign) and isinstance(node.targets[0],ast.Name) and node.targets[0].id in ('ORBITALS','ANCHORS','WEIGHTS'):
  data[node.targets[0].id]=ast.literal_eval(node.value)
assert set(data)=={'ORBITALS','ANCHORS','WEIGHTS'}
upperdata=base64.b85encode(lzma.compress(json.dumps(data,separators=(',',':')).encode(),preset=6)).decode('ascii')
upper_head=upper[:upper.index('ORBITALS=')];upper_tail=upper[upper.index('def upper_bound():'):]
def blob(name,payload):
 return '\n'+name+'=(\n'+'\n'.join(repr(payload[i:i+2048]) for i in range(0,len(payload),2048))+'\n)\n'
upper_comp=upper_head+blob('UPPERDATA',upperdata)+"\n_u=json.loads(lzma.decompress(base64.b85decode(UPPERDATA)));ORBITALS=_u['ORBITALS'];ANCHORS=_u['ANCHORS'];WEIGHTS=_u['WEIGHTS'];del _u\n"+upper_tail
comp=(p/'compress_ext36.py').read_text();comp=comp[comp.index('def orbits('):comp.index('def project(')]
decoder='''
def reconstruct(meta,payload):
 raw=lzma.decompress(base64.b85decode(payload));offset=0;co={};bits={}
 for key,b,n,nb in meta:
  t=n*nb;z=np.frombuffer(raw[offset:offset+t],dtype=np.uint8).reshape(nb,n).T.copy()
  a=z.view('<i4' if nb==4 else '<i8').reshape(n);co[key]=a;bits[key]=b;offset+=t
 assert offset==len(raw)
 x,f=layout();out={}
 def decode(key,O,shape):
  w=co[key];off=0;result=[]
  for group in O:
   A=np.zeros(shape)
   for i,j,sg in group:
    if sg.any():A[i,j]=sg*int(w[off])/2**bits[key];off+=1
   result.append(A)
  assert off==len(w);return np.array(result)
 out['X']=decode('X',x,(64,64))
 for k in ('F0','F1'):
  out[k]=decode(k+'r',[q[0] for q in f],(98,98))+1j*decode(k+'i',[q[1] for q in f],(98,98))
 for k in ('F2','F3'):
  i,j=np.triu_indices(38)
  r=co[k+'r'].reshape(15,-1)/2**bits[k+'r'];im=co[k+'i'].reshape(15,-1)/2**bits[k+'i']
  a=np.zeros((15,38,38),complex);a[:,i,j]=r+1j*im;a[:,j,i]=a[:,i,j].conj();out[k]=a
 out['mu']=co['mu']/2**bits['mu']
 return out
'''
header='''# Certified finite Hubbard 8x8 periodic U=8 N_up=N_down=28.
# Original PQG/local moment framework from detochenko LTS PR #346726,
# head 233385b42ab8b2674d3e3724f8315071903efe11, source blob
# ca1b7e106f633520c9e577363dd4fabe32c18a07, Apache-2.0.
# Our original ext36: prior 28 ordered pairs plus 8 axial two-hop pairs.
# Compressed dual only a proposal; exact independent rational certificate.
# Unchanged own prior Slater correlated upper, losslessly compressed source data.
import os
for e in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[e]='1'
import base64,lzma,itertools,math,sys,time,resource,json,gc
from collections import deque
from fractions import Fraction
import numpy as np
orig=sys.modules[__name__]
EPS=2.0**-53;G1=128*EPS;G2=4096*EPS
'''
main='''
if __name__=='__main__':
    t=time.perf_counter();hi=upper_bound()
    print('# prior exact upper',str(hi),'seconds',time.perf_counter()-t,flush=True)
    w=reconstruct(META,PAYLOAD)
    proposal=Relaxation(8,8.,56,operator_extra(8,'ext36'))
    solver=Solver(proposal);best=-10;winner=None
    for X,Fm,mu in solver.certificate(w['X'],solver.reduce([w[f'F{i}'] for i in range(4)]),stops=tuple(range(21))+(24,28,32,48)):
        v=certified_lower(proposal,X,Fm,mu)
        if v>best:best=v;winner=dict(X=X,mu=mu,**{f'F{i}':a for i,a in enumerate(Fm)})
    assert winner is not None
    del proposal,solver,w,X,Fm,mu;gc.collect()
    model=exact_relaxation(8,8,56,'ext36')
    lo=lower_eval(model,winner,8,8,56,None)
    floor=Fraction((lo*1000000).__floor__(),1000000)
    print('# raw lower',str(lo),'seconds',time.perf_counter()-t,'RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    print(json.dumps({'interval':[str(floor),str(hi)]}))
'''
for tag in ('29','27'):
 w=json.loads((p/f'orbit_{tag}.json').read_text());payload='\nMETA='+repr(w['meta'])+blob('PAYLOAD',w['payload'])
 s=header+upper_comp+torus+lower+'\n'+ex+'\n'+comp+'\n'+decoder+payload+main
 size=len(s.encode());print(tag,'bytes',size)
 if size<=500000:
  d=p/'standalone';d.mkdir(exist_ok=True);(d/'run.py').write_text(s);compile(s,'run.py','exec');print('encoded tag',tag);break
else:raise RuntimeError('size cap')
