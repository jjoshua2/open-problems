import sys,time,numpy as np,jax; jax.config.update('jax_enable_x64',True); sys.path[:0]=['/home/claude/ext-verifier','pkg']
import heg,export,state
from qrec_verify import continuum as C
class M:
    def __init__(s,f): s.f=f
    def apply(s,v,x): return s.f(v,x)
F='/mnt/project-files/heg3d-cubes-q14/runs/b114_10.npz'
for n,meth,b in (((9,9),'fwdlap',4),((15,9),'hessian',4),((27,0),'fwdlap',4),((65,65),'fdpsi',2)):
    g=export.gas(n,50.); r=np.random.default_rng(1); th=heg.transfer(g,F); th[g.lab=='T']*=8; X=g.uniform(b,1); p=export.params(g,th); m=g.measure(X); I=export.inst(n,50.); cell=C.cell_from_instance(I); mod=M(state.build(I)); t=time.time(); lp=np.asarray(state.build(I)(p,X)[1]); e=[np.asarray(v) for v in jax.jit(C.local_energy_parts_fn(mod,p,cell,C.Ewald.build(cell.A),meth))(X)]; u=1e6/g.n
    print(n,meth,f'{time.time()-t:.1f}s','logpsi',abs(lp-m['lp']).max(),'E diff uHa/e',np.abs(e[0].real*u-m['E']).max(),'of',np.abs(m['E']).max().round(0),'lap',np.abs(e[1]*u-m['Kl']).max(),'grad',np.abs(e[2]*u-m['Kg']).max(),flush=True)
