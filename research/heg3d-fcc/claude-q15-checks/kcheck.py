# python kcheck.py CELL NU:ND RS [full] : our kernels against the verifier's own logpsi and local energy, on 2 uniform random and 2 equilibrated configurations
import sys,time,numpy as np,jax; jax.config.update('jax_enable_x64',True); sys.path[:0]=['/home/claude/ext-verifier','pkg']
import heg,export,state,ctypes
from qrec_verify import continuum as C
class M:
    exported=True
    def __init__(s,f): s.f=f
    def apply(s,v,x): return s.f(v,x)
c,u,rs=sys.argv[1:4]; n=tuple(int(v) for v in u.split(':')); g,th,z=export.load(f'runs/h{c}_{rs}.npz',n,float(rs)); I=export.inst(n,float(rs)); cell=C.cell_from_instance(I); assert abs(cell.A-g.A).max()<1e-9*float(rs)
X=np.concatenate([g.uniform(2,11),z['X'][[3,77]]]); p={k:jax.numpy.asarray(v) for k,v in export.params(g,th).items()}; m=g.measure(X); mod=M(state.build(I)); lp=np.real(np.asarray(jax.jit(C.logpsi_fn(mod,p))(X))); q=1e6/g.n
k=np.zeros(4); heg.lib.logs(4,heg.P(np.ascontiguousarray(X)),heg.P(k)); heg.lib.drift.restype=ctypes.c_double; dr=[heg.lib.drift(heg.P(np.ascontiguousarray(X[j])),300,ctypes.c_double(.3*float(rs)),ctypes.c_uint64(5+j)) for j in (2,3)]
print(c,rs,I['instance_id'],f"logpsi rel diff {np.max(abs(lp-m['lp'])/np.maximum(1,abs(lp))):.1e} sampler value {np.max(abs(lp-k)/np.maximum(1,abs(lp))):.1e} drift after 300 one-electron moves {max(map(abs,dr)):.1e}",flush=True)
for meth in (('fwdlap','hessian') if len(sys.argv)>4 else ('fwdlap',)):
    t=time.time(); f=jax.jit(C.local_energy_parts_fn(mod,p,cell,C.Ewald.build(cell.A),meth)); e=[np.concatenate([np.asarray(f(X[i:i+1])[j]) for i in range(4)]) for j in range(1)]; r=[f(X[i:i+1]) for i in range(4)]; e=[np.concatenate([np.asarray(a[j]) for a in r]) for j in range(3)]
    print(' ',meth,f'{time.time()-t:.0f}s','E',(e[0].real*q).round(1),'max diff uHa/e: E',f"{abs(e[0].real*q-m['E']).max():.1e} lap {abs(e[1]*q-m['Kl']).max():.1e} grad {abs(e[2]*q-m['Kg']).max():.1e}",flush=True)
