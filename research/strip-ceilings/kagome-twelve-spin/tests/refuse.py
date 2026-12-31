"""refuse.py run.py: gates that are not orthogonal, not invariant or not even under turning over all spins must be refused or charged"""
import importlib.util,sys,numpy as np; s=importlib.util.spec_from_file_location('m',sys.argv[1]); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); G=m.gate(); print('gate error bound %.1e, largest |G^T G - 1| %.1e'%(m.gate_error(G),max(np.linalg.norm(g.T@g-np.eye(len(g))) for g in G)))
def attempt(name,H):
    try: print(name,'charged %.1e'%m.gate_error(H))
    except AssertionError: print(name,'refused')
for eps in (1e-9,1e-6,1e-2):
    H=[g.copy() for g in G]; c,s_=np.cos(eps),np.sin(eps)
    for k in (4,8):                 # rotation between two states of equal S^z, and the same for the states turned over
        n=len(H[k]); i,j=(3,5) if k==4 else (n-4,n-6); a,b=H[k][i].copy(),H[k][j].copy(); H[k][i]=c*a-s_*b; H[k][j]=s_*a+c*b
    attempt(f'{eps} not invariant:',H); attempt(f'{eps} not orthogonal:',[g*(1+eps) for g in G]); H=[g.copy() for g in G]; H[4]=H[4]*(1+eps); attempt(f'{eps} not even:',H)
