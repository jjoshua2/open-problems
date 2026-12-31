import sys,time,numpy as np,importlib.util,os
os.environ["QMBL_BUILD_DIR"]="/tmp/qb"; name,lx,ly,ns=sys.argv[1],*map(int,sys.argv[2:5]); L=lx*ly; f={}
for v in ("new","old"):
    d="pk_%s_%s"%(name,v); sp=importlib.util.spec_from_file_location("hs_"+v,d+"/host_state.py"); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); f[v]=m.build(d+"/state.npz")
nn=np.load("pk_%s_new/state.npz"%name)["nn"]; x=np.load("pk_%s_new/configs.npz"%name)["x"][:32].astype(np.int8); g=np.random.default_rng(3); l=np.asarray(f["old"](x)); f["new"](x); T=0; Y=[];O=[];acc=0
def prop(x):
    y=x.copy(); 
    if g.random()<.25: i,j=g.choice(L,2,replace=False); y[[i,j]]=x[[j,i]]; y[[L+i,L+j]]=x[[L+j,L+i]]; return y
    while True:
        t,i=g.integers(2),g.integers(L); j=nn[i,g.integers(4)]
        if x[t*L+i] and not x[t*L+j]: y[t*L+i]=0; y[t*L+j]=1; return y
for k in range(ns):
    y=np.array([prop(c) for c in x]); t=time.time(); o=np.asarray(f["new"](y)); T+=time.time()-t; ok=np.log(g.random(len(x)))<2*(o.real-l.real); x=np.where(ok[:,None],y,x); l=np.where(ok,o,l); acc+=ok.mean()
    if k%max(1,ns//6)==ns//6-1: Y.append(y); O.append(o)
Y=np.concatenate(Y); O=np.concatenate(O); r=np.concatenate([np.asarray(f["old"](Y[i:i+33])) for i in range(0,len(Y),33)]); D=O-r; print("chains: core-ms per amplitude %.1f, accepted %.2f, largest difference %.1e, phase %.1e"%(T/ns/32*4e3,acc/ns,abs(D.real).max(),abs(np.exp(1j*D.imag)-1).max()))
