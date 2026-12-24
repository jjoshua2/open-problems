import sys,time,numpy as np,jax; jax.config.update('jax_enable_x64',True); sys.path[:0]=['/home/claude/ext-verifier','pkg']
import heg,export,state
from qrec_verify import continuum as C
f,n,rs=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]); g,th,z=export.load(f,n,rs); p=export.params(g,th); I=export.inst(n,rs); fn=jax.jit(state.build(I)); X=z["X"][:16]; m=g.measure(X)
s,l=fn(p,X); d=np.asarray(l)-m['lp']; print('logpsi parity',np.abs(d).max(),'signs',np.unique(np.asarray(s)))
t=time.time(); [jax.block_until_ready(fn(p,X)) for _ in range(20)]; print('jax logpsi ms/cfg',(time.time()-t)/20/16*1e3)
class M:
    def __init__(s,f): s.f=f
    def apply(s,v,x): return s.f(v,x)
cell=C.cell_from_instance(I); ew=C.Ewald.build(cell.A); mod=M(state.build(I))
e=jax.jit(C.local_energy_parts_fn(mod,p,cell,ew,'fwdlap')); r=e(X); t=time.time(); r=[np.asarray(v) for v in e(X)]; print('eloc ms/cfg',(time.time()-t)/16*1e3); u=1e6/n; print('E parity uHa/e',np.abs(np.real(r[0])*u-m['E']).max(),'lap',np.abs(r[1]*u-m['Kl']).max(),'grad',np.abs(r[2]*u-m['Kg']).max())
