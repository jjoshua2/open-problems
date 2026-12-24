"""new fast engine: same chains, energies and log psi as the first version for the same random numbers, on several cells"""
import ctypes,sys,numpy as np,pbf,fast,hubbf as H,os,time
old=ctypes.CDLL(os.path.abspath('libfast_v1.so')); new=fast.lib
for f in sys.argv[1:]:
    st,d=pbf.load(f); R=fast.Resp(st,(.4,),1); L=st.geo.L; x0=d['x'][:8].copy(); out=[]
    for l in (old,new): fast.lib=l; x=x0.copy(); r=H.seeds(8,3); t=time.time(); o=R.run(d['coef'],float(d['c0']),x,r,burn=2,ns=1,thin=2); out.append((o,x,time.time()-t))
    (a,xa,ta),(b,xb,tb)=out; print(f,'same chains',(xa==xb).all(),'dE',abs(a[1]-b[1]).max(),'dlog',abs(a[2]-b[2]).max(),'drift',a[3],b[3],'time',round(ta,2),round(tb,2))
