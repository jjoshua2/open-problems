import sys; from ss12 import *; f=torch.float32; t0=time.time(); say=lambda *a: print(f'{time.time()-t0:.0f}s',*a,flush=True); torch.set_num_threads(int(sys.argv[4])); LIM=float(sys.argv[5])
z=pickle.load(open(sys.argv[1],'rb')); S=z[0] if isinstance(z,(tuple,list)) else z; H=len(S.AL)//2; L=Seam12S(H,.6792,int(sys.argv[2])); say(H,S.size(),len(L.inb),len(L.cross),len(L.inner),len(L.plain))
if len(sys.argv)>6: S.truncate(int(sys.argv[6]))
clean=lambda G: [(lambda u,_,v: (u@v).to(f))(*torch.linalg.svd(g.to(T64),full_matrices=False)) for g in G]; idx=[torch.triu_indices(q,q,1) for q in ND12]
src=open('fit12.txt').read().replace("        return e\n","        n_[0]+=1\n        if n_[0]%10==1: say(n_[0],'%.7f'%((best[0]+L.pl)/L.n))\n        return e\n"); n_=[0]; exec(src)
E=L.values(S.AL); O={q:v.detach() for q,v in L.dens(E).items()}; say('densities'); G0=clean(torch.load(sys.argv[7]))
while time.time()-t0<LIM: G0=fit12(O,G0,25); torch.save(G0,sys.argv[3]); say('fit','%.7f'%((float(L.energy(O,G0))+L.pl)/L.n))
