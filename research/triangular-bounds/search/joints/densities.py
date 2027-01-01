"""python densities.py RUN.py STATE.pkl OUT.npz: densities of the edge spins of a strip state in operator words (six and ten spins), computed with the routines of the proof program, and the bulk energy of
two columns.  STATE.pkl holds (AL, C) as run.py finds them: S=optimise(...); (S.AL, S.C[-1])"""
import numpy as np, sys,time,importlib.util,pickle,math
sp=importlib.util.spec_from_file_location('entry',sys.argv[1]); m=importlib.util.module_from_spec(sp); sys.modules['entry']=m; sp.loader.exec_module(m)
A,C=pickle.load(open(sys.argv[2],'rb')); t=time.time(); ch=m.Channel(A,C,log=lambda *a:None); W=ch.W; h,v,d=m.rot(1),m.rot(-1),m.rot(-1); out={}
toB=lambda M: M.reshape([4]*6).transpose(5,4,3,2,1,0)      # -> T0 T1 t1 T2 t2 T3
for s in 'AB':
    T=m.Tensors(ch,s,lambda *a:print('%.0f'%(time.time()-t),*a,flush=True)); g=(lambda M:M.reshape([4]*6)) if s=='A' else toB; out['M6'+s]=g(T.M6)
    for x in (1,2,3):
        for p in (1,2,3): out['near%s%d%d'%(s,x if s=='A' else 3-x,p)]=g(T.near[x,p][0])          # column x of r (A: 1,2,3) or of s (B: 0,1,2)
    w=T.wide()[0]; out['wide'+s]=w if s=='A' else w.reshape([4]*10).transpose(9,8,7,6,5,4,3,2,1,0).reshape(1024,1024); del T
E=0
for y in range(2,W-2):
    for q,M in [((1,y),h)]+([((0,y+1),v)] if y<W-3 else []):
        R,e=ch.rdm([(0,y),q]); E+=2*sum(M[a,c]*float(np.einsum('ij,i,j->',R,m.OPS[a].reshape(4),m.OPS[c].reshape(4))) for a in range(3) for c in range(3))
    if y<W-3: R,e=ch.rdm([(0,y+1),(1,y)]); E+=2*sum(d[a,c]*float(np.einsum('ij,i,j->',R,m.OPS[a].reshape(4),m.OPS[c].reshape(4))) for a in range(3) for c in range(3))
np.savez(sys.argv[3],bulk=E,W=W,**out); print('done',time.time()-t,'bulk',E)
