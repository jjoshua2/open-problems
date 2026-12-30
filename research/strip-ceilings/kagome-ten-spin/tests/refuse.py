"""refuse.py run.py: gates that are not orthogonal or not invariant must be refused or charged, and gate_error must be above the true distance"""
import importlib.util,sys,numpy as np; s=importlib.util.spec_from_file_location('m',sys.argv[1]); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); G=m.gate(); print('gate error bound %.1e, |G^T G - 1| %.1e'%(m.gate_error(G),np.linalg.norm(G.T@G-np.eye(1024))))
z=m.UPS-5.; V=np.concatenate([x for v in m.total_spin(10).values() for x in v],1); rng=np.random.default_rng(1)
# rotation by a small angle about z times a flip-symmetric S^z-conserving but not invariant matrix: diagonal exp of S^z_1 S^z_2 is not orthogonal; use a real rotation between two states with equal S^z
for eps in (1e-9,1e-6,1e-2):
    H=G.copy(); i,j=3,5; c,s_=np.cos(eps),np.sin(eps); R=np.eye(1024)
    for a,b in ((i,j),(1023-i,1023-j)): R[a,a]=R[b,b]=c; R[a,b]=-s_; R[b,a]=s_
    try: print(eps,'not invariant: charged %.1e'%m.gate_error(R@G))
    except AssertionError: print(eps,'not invariant: refused')
    try: print(eps,'not orthogonal: charged %.1e'%m.gate_error(G*(1+eps)))
    except AssertionError: print(eps,'not orthogonal: refused')
print({k:len(v) for k,v in m.all_terms().items()})
