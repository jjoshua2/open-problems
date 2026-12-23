"""48 configurations with log psi from the from-scratch engine in double precision, signs by electrons ordered by site: configs.py state.npz package"""
import os,sys,numpy as np; h=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.dirname(h)]; import pbf,loc,hubbf as H
st,d=pbf.load(sys.argv[1]); R=loc.Resp(st,(.4,),1); x=d['x'][:48].copy(); n=len(x); ol=R.run(d['coef'],float(d['c0']),x.copy(),H.seeds(n,1),ns=1,thin=0,eloc=False)[2][0]
f=R.feat(x,h=False)[0]; a=float(d['c0'])+f.astype(float)@d['coef']; s=st.evaluate(x,eloc=False)[2]*np.sign(a); to=np.concatenate([(x>>1)&1,x&1],1).astype(np.int8); np.savez(os.path.join(sys.argv[2],'configs.npz'),x=to,logpsi=ol+1j*np.where(s<0,np.pi,0))
