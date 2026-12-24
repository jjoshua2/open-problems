"""stand-alone verifier package: make.py trained_state.npz outdir"""
import os,sys,re,numpy as np; h=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(h)); import pbf,fast
st,d=pbf.load(sys.argv[1]); o=sys.argv[2]; os.makedirs(o,exist_ok=True); g=st.geo; R=fast.Resp(st,(.4,),1)
np.savez_compressed(os.path.join(o,"state.npz"),L=g.L,N=sum(st.N),U=st.U,lattice=np.array([g.lx,g.ly]),stripe_period=g.lam,smoothing_time=.4,nn=g.nn,nb=g.nb,nbB=g.nbB,nsh=R.nsh,ncl=R.ncl,nbS=R.nbS,shS=R.shS,ycl=R.ycl,Phi=R.Phi,eta=R.eta,g=R.g,bPhi=R.bPhi,coef=d["coef"],c0=d["c0"],**{q:getattr(st,q) for q in ("B","h0","h","w","u","v","t0","t","e0","e")})
rd=lambda f: open(os.path.join(h,f)).read(); c=rd("fast_host.cpp").replace('#include "fast2.cpp"\n',rd("../fast2.cpp")).replace('#include "loc.cpp"\n',rd("../loc.cpp")); open(os.path.join(o,"fast_host.cpp"),"w").write(c); open(os.path.join(o,"host_state.py"),"w").write(rd("host_state.py"))
