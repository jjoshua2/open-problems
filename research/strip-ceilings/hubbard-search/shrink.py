"""small start state from a large one: shrink.py in.pkl out.pkl D1,D2,..."""
import sys,pickle; sys.path.insert(0,'/home/user/hub/run')
from build import *
import types
m=types.ModuleType('m'); exec(compile(fill(parts(),'0','[]','0','').split('DATA="""')[0],'parts','exec'),m.__dict__)
d=pickle.load(open(sys.argv[1],'rb')); t=m.time.time(); Q=m.strip_hamiltonian(d['strings'],.03); s=m.Half(Q,28); s.start(d['A'],d['C']); print('middle',s.middle(8),'%.1f'%(m.time.time()-t))
for D in map(int,sys.argv[3].split(',')): print(D,s.cycle(D,0 if D>300 else 4,2 if D>300 else 4),s.size(16),'%.1f'%(m.time.time()-t),flush=True)
pickle.dump(dict(A=s.A,C=s.C),open(sys.argv[2],'wb'))
