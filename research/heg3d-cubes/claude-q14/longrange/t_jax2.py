import sys,time,numpy as np,jax; jax.config.update('jax_enable_x64',True); sys.path[:0]=['/home/claude/ext-verifier','pkg']
import heg,export,state
from qrec_verify import continuum as C
class M:
    def __init__(s,f): s.f=f
    def apply(s,v,x): return s.f(v,x)
for n,meth,b in ((14,'fwdlap',4),(14,'hessian',4),(38,'fwdlap',2)):
    g=heg.Gas(n,10.); r=np.random.default_rng(1); th=g.carry(np.load('/home/claude/w/p66_10.npz'),66,10.); th[g.lab=='T']=r.normal(size=36)*1e-1; th[g.lab=='ps']=.01*r.normal(size=8); th[g.lab=='bc']=.05*r.normal(size=8); th[g.lab=='bs']=.05*r.normal(size=8); X=g.start(b,1); p=export.params(g,th); m=g.measure(X); I=export.inst(n,10.); cell=C.cell_from_instance(I); mod=M(state.build(I)); t=time.time(); e=[np.asarray(v) for v in jax.jit(C.local_energy_parts_fn(mod,p,cell,C.Ewald.build(cell.A),meth))(X)]; u=1e6/n
    print(n,meth,f'{time.time()-t:.1f}s','E diff uHa/e',np.abs(e[0].real*u-m['E']).max(),'of',np.abs(m['E']).max().round(0),'lap',np.abs(e[1]*u-m['Kl']).max(),'grad',np.abs(e[2]*u-m['Kg']).max(),flush=True)
