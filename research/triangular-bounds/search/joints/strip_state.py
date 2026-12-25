"""python strip_state.py MODEL.pkl D OUT.pkl [sweeps]: ground state of the strip Hamiltonian in MODEL.pkl (a Model of ../strip.py, alone or first in a tuple) at bond dimension D,
and its two edges; written as (Cell, top Edge3, bottom Edge3)"""
from edges import *
if __name__=='__main__':
    t=time.time(); D=int(sys.argv[2]); q=pickle.load(open(sys.argv[1],'rb')); mod=q[0] if isinstance(q,(tuple,list)) else q; S=optimise(mod,[(D,int(sys.argv[4]) if len(sys.argv)>4 else 20)],log=lambda *a,**k:0); c=Cell(S.AL,S.C[-1]); print('energy per column',S.energy(),'%.0f s'%(time.time()-t),flush=True)
    N=400 if D<=64 else 250; e,f=Edge3(c,'top',N=N),Edge3(c,'bot',N=N); print('edge numbers',e.n,f.n,'errors',e.err,f.err,'%.0f s'%(time.time()-t)); pickle.dump((c,e,f),open(sys.argv[3],'wb'))
