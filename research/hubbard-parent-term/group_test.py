import sys,time,numpy as np,importlib.util,os
os.environ["QMBL_BUILD_DIR"]="/tmp/qb"; name,lx,ly,nr,start=sys.argv[1],*map(int,sys.argv[2:6]); L=lx*ly; R={}
z=np.load("pk_%s_new/state.npz"%name); nb=np.concatenate([z["nn"],z["dg"]],1); X=np.load("pk_%s_new/configs.npz"%name)["x"]; rows=[]
for x in X[start:start+2]:
    r=[x]
    for t in range(2):
        for i in range(L):
            for j in nb[i]:
                if x[t*L+i] and not x[t*L+j]: y=x.copy(); y[t*L+i]=0; y[t*L+j]=1; r.append(y)
    rows.append(r)
print("hops",[len(r) for r in rows]); full=np.array(rows[0]+rows[1],np.int8); g=np.random.default_rng(1)
for v in ("new","old"):
    d="pk_%s_%s"%(name,v); sp=importlib.util.spec_from_file_location("hs_"+v,d+"/host_state.py"); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); f=m.build(d+"/state.npz")
    if v=="old": pick=np.sort(g.choice(len(full),nr,replace=False)); xx=full[pick]
    else: xx=full
    f(X[:4]); t=time.time(); y=np.asarray(f(xx)); t=time.time()-t; R[v]=y; print(v,len(xx),"rows, core-ms per amplitude %.1f"%(t/len(xx)*4e3 if v=="old" else t/len(xx)*2e3),flush=True)
D=R["new"][pick]-R["old"]; print("largest difference log|psi| %.1e, phase %.1e, median %.1e; smallest log|psi| below the largest %.1f"%(abs(D.real).max(),abs(np.exp(1j*D.imag)-1).max(),np.median(abs(D.real)),np.ptp(R["old"].real)))
