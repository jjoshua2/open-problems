"""summed package on Markov chains as the verifier runs them: speed, and against a fresh package after many steps"""
import os,sys,time,numpy as np,importlib.util as iu
def load():
    sp=iu.spec_from_file_location("pk",os.path.join(sys.argv[1],"host_state.py")); pk=iu.module_from_spec(sp); sp.loader.exec_module(pk); return pk.build(os.path.join(sys.argv[1],"state.npz"))
lp=load(); z=np.load(os.path.join(sys.argv[1],"configs.npz")); L=z["x"].shape[1]//2; nn=np.load(os.path.join(sys.argv[1],"state.npz"))["nn"]; rng=np.random.default_rng(3); x=z["x"][np.arange(64)%48].copy(); l=lp(x).real; T=int(sys.argv[2]); t=time.time(); acc=0; worst=0; R=np.arange(64)
for k in range(T):
    y=x.copy(); i=rng.integers(L,size=64); j=nn[i,rng.integers(4,size=64)]; s=rng.integers(2,size=64); ex=rng.random(64)<.25
    for q in range(2): m=ex|(s==q); y[R[m],q*L+i[m]],y[R[m],q*L+j[m]]=x[R[m],q*L+j[m]],x[R[m],q*L+i[m]]
    v=lp(y).real; a=np.log(rng.random(64))<2*(v-l); acc+=a.mean(); x[a]=y[a]; l[a]=v[a]
print("ms per step of 64 chains",1e3*(time.time()-t)/T,"acc",acc/T,"after the chains against a fresh package",abs(load()(np.repeat(x,2,0))[::2].real-l).max())
