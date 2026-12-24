import sys,numpy as np,pbf   # tables and response of a, orbitals of b
a,d=pbf.load(sys.argv[1]); b,_=pbf.load(sys.argv[2]); u,_,v=np.linalg.svd(b.Phi[0].T@a.Phi[0]); print('log overlap',np.linalg.slogdet(a.Phi[0].T@b.Phi[0])[1]); pbf.PState(a.geo,*a.N,[b.Phi[0]@(u@v)],a.U,**{k:getattr(a,k) for k in a.KEYS}).save(sys.argv[3],coef=d['coef'],c0=d['c0'],taus=[.4],rmax=1,x=d['x'])
