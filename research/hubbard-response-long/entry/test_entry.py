"""package against the training engine: chains, connected rows, isolated rows, and signs against electrons ordered by site"""
import os,sys,numpy as np; h=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.dirname(h)]; import pbf,loc,hubbf as H,importlib.util as iu
sp=iu.spec_from_file_location("pk",os.path.join(sys.argv[2],"host_state.py")); pk=iu.module_from_spec(sp); sp.loader.exec_module(pk); lp=pk.build(os.path.join(sys.argv[2],"state.npz")); st,d=pbf.load(sys.argv[1]); g=st.geo; L=g.L; R=loc.Resp(st,(.4,),1); rng=np.random.default_rng(1); nc=16; x=d["x"][:nc].copy(); to=lambda c: np.concatenate([(c>>1)&1,c&1],1).astype(np.int8); w=0; bad=0
def ref(c): f,_,_,l=R.feat(c,h=False); sg=st.evaluate(c,eloc=False)[2]; a=float(d["c0"])+f.astype(float)@d["coef"]; return l+np.log(abs(a)),sg*np.sign(a)
def move(c,z): i=rng.integers(L); j=g.nn[i,rng.integers(4)]; b=1+rng.integers(3); m=(c[z,i]^c[z,j])&b; c[z,i]^=m; c[z,j]^=m
def cmp(c,v):
    global w,bad; l,s=ref(c); w=max(w,abs(v.real-l).max()); bad+=(np.cos(v.imag)*s<0).sum()
for k in range(120):
    for z in range(nc): move(x,z)
    n=(x&1).sum(1); assert (n==st.N[0]).all() and ((x>>1).sum(1)==st.N[1]).all(); v=lp(to(x))
    if k%6==0: cmp(x,v)
con=np.repeat(x[:3],40,0); [move(con,z) for z in range(len(con))]; cmp(con,lp(to(con))); print("max |d log psi| (float32 features)",w,"sign errors",bad)
