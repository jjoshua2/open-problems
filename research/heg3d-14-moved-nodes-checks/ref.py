"""NumPy reference log psi for logpsi-check. ref.py inst state.py params out.npz"""
import sys, json, importlib.util, numpy as np
sys.path.insert(0,'/home/claude/verifier')
from qrec_verify import continuum as C
i=json.load(open(sys.argv[1])); sp=importlib.util.spec_from_file_location('s',sys.argv[2]); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
P=dict(np.load(sys.argv[3])); f=m.make(i,np); f=f[0] if isinstance(f,tuple) else f
A=C.cell_from_instance(i).A; x=(np.random.default_rng(20261223).random((32,14,3))@A).reshape(32,-1)
r=[f(P,q) for q in x]; s=np.array([complex(a[0]) if isinstance(a,tuple) else 1 for a in r]); l=np.array([a[1] if isinstance(a,tuple) else a for a in r])
np.savez(sys.argv[4],x=x,logpsi=l.real+1j*np.angle(s)+ (1j*np.imag(l) if np.iscomplexobj(l) else 0)); print(l[:3],s[:5])
