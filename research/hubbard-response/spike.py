import sys;PK=sys.argv[5]
import sys,numpy as np,pbf,sym,hubbf as H,os,importlib.util as iu
st,d=pbf.load('final.npz'); R=sym.Resp(st,(.4,),1); g=st.geo; L=g.L; c,c0=d['coef'],float(d['c0']); N=42
sp=iu.spec_from_file_location("pk","../"+PK+"/host_state.py"); pk=iu.module_from_spec(sp); sp.loader.exec_module(pk); lp=pk.build("../"+PK+"/state.npz"); lq=pk.build("../"+PK+"/state.npz"); to=lambda c: np.concatenate([(c>>1)&1,c&1],1).astype(np.int8)
rng=np.random.default_rng(5)
def chess(): s=np.zeros(L,np.int8); e=np.flatnonzero((g.lat.x+g.lat.y)%2==0); s[rng.permutation(e)[:N]]=3; return s
mode=sys.argv[1]; x=np.stack([chess() for _ in range(64)]) if mode=='chess' else H.random_conf(g.lat,64,N,N,9); r=H.seeds(64,77)
fresh=lambda X: lq(np.tile(to(X),(513//len(X)+1,1)))[:len(X)].real      # more than 512 rows: every row from scratch
# 1. engine: value it holds against a fresh one, after every sweep
w=[];
for k in range(int(sys.argv[2])):
    oc,_,l,ow,info=R.srun(c,c0,x,r,ns=1,thin=1,eloc=False); v=fresh(oc[0]); e=abs(v-l[0]); w.append(e.max()); 
    if e.max()>1e-6 or l.max()>0: q=e.argmax(); print('engine sweep',k,'chain',q,'holds',l[0,q],'fresh',v[q],'drift',info[1],flush=True)
print('engine worst',max(w),'median of worst',np.median(w))

# 2. verifier package on Metropolis chains from the same start, every value against a fresh one
x=np.stack([chess() for _ in range(64)]) if mode=='chess' else H.random_conf(g.lat,64,N,N,9); nn=g.nn; l=lp(to(x)).real; w=[]; R_=np.arange(64)
for k in range(int(sys.argv[3])):
    y=x.copy(); i=rng.integers(L,size=64); j=nn[i,rng.integers(4,size=64)]; b=np.where(rng.random(64)<.25,3,1+rng.integers(2,size=64)); m=(y[R_,i]^y[R_,j])&b; y[R_,i]^=m; y[R_,j]^=m
    v=lp(to(y)).real; a=np.log(rng.random(64))<2*(v-l); x[a]=y[a]; l[a]=v[a]
    if k%int(sys.argv[4])==0: f=fresh(y); e=np.where(np.isneginf(v),0,abs(f-v)); w.append(e.max()); q=e.argmax(); np.isneginf(v).any() and print("package step",k,"zeros at chains",np.flatnonzero(np.isneginf(v)),"fresh",f[np.isneginf(v)]); (e.max()>1e-6 or v.max()>0) and print('package step',k,'chain',q,'gives',v[q],'fresh',f[q],flush=True)
print('package worst',max(w),'median of worst',np.median(w),'checked',len(w)*64)
