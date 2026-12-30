import sys,time,numpy as np,importlib.util,os
os.environ["QMBL_BUILD_DIR"]="/tmp/qb"; os.makedirs("/tmp/qb",exist_ok=True); R={}
for v in ("new","old"):
    d="pk_%s_%s"%(sys.argv[1],v); sp=importlib.util.spec_from_file_location("hs_"+v,d+"/host_state.py"); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    f=m.build(d+"/state.npz"); f=getattr(f,"logpsi",f); z=np.load(d+"/configs.npz"); x=z["x"]; f(x[:4]); t=time.time(); y=np.asarray(f(x)); t=time.time()-t; R[v]=y
    dy=y-z["logpsi"]; print(v,"%.1f core-ms per amplitude"%(t/len(x)*1e3*os.cpu_count()),"largest error in log|psi| %.1e, phase %.1e"%(abs(dy.real).max(),abs(np.exp(1j*dy.imag)-1).max()),flush=True)
print("new - old",abs(R["new"]-R["old"]).max())
