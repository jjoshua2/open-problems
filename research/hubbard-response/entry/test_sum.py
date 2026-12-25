"""summed package against the training engine (sym) and a from-scratch sum; writes configs.npz: test_sum.py state.npz package"""
import os,sys,numpy as np; h=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.dirname(h)]; import pbf,loc,sym,hubbf as H,importlib.util as iu
sp=iu.spec_from_file_location("pk",os.path.join(sys.argv[2],"host_state.py")); pk=iu.module_from_spec(sp); sp.loader.exec_module(pk); lp=pk.build(os.path.join(sys.argv[2],"state.npz")); st,d=pbf.load(sys.argv[1]); g=st.geo; L=g.L; R=sym.Resp(st,(.4,),1); A=loc.Resp(st,(.4,),1); c,c0=d["coef"],float(d["c0"]); to=lambda c: np.concatenate([(c>>1)&1,c&1],1).astype(np.int8)
def amp(X): # from scratch, parity by counting inversions
    ls=[];sg=[]
    for m in R.map:
        Y=np.zeros_like(X); Y[:,m]=X; p=np.ones(len(X))
        for q in range(len(X)):
            for b in (1,2): z=m[np.flatnonzero(X[q]&b)]; p[q]*=(-1)**int(np.triu(z[:,None]>z[None],1).sum()%2)
        f=A.feat(Y,h=False)[0]; l=A.run(c,c0,Y.copy(),H.seeds(len(Y),1),ns=1,thin=0,eloc=False)[2][0]; ls.append(l); sg.append(np.sign(c0+f.astype(float)@c)*st.evaluate(Y,eloc=False)[2]*p)
    ls=np.array(ls); m=ls.max(0); a=(np.array(sg)*np.exp(ls-m)).sum(0); return m+np.log(abs(a)),np.sign(a)
x=d["x"][:48].copy(); x=R.srun(c,c0,x,H.seeds(48,3),burn=3,ns=1,thin=1,eloc=False); X,ol=x[0][0],x[2][0]; l,s=amp(X); v=lp(to(X)); print("package - scratch",abs(v.real-l).max(),"sampler - scratch",abs(ol-l).max(),"sign errors",int((np.cos(v.imag)*s<0).sum()))
np.savez(os.path.join(sys.argv[2],"configs.npz"),x=to(X),logpsi=l+1j*np.where(s<0,np.pi,0))
rng=np.random.default_rng(2); Y=np.repeat(X[:3],40,0)
for z in range(len(Y)): i=rng.integers(L); j=g.nn[i,rng.integers(4)]; b=1+rng.integers(3); m=(Y[z,i]^Y[z,j])&b; Y[z,i]^=m; Y[z,j]^=m
l,s=amp(Y); v=lp(to(Y)); print("connected rows",abs(v.real-l).max(),"sign errors",int((np.cos(v.imag)*s<0).sum()))
