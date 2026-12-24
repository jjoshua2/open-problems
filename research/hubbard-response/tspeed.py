import ctypes,sys,numpy as np,pbf,fast,hubbf as H,os,time
old=ctypes.CDLL(os.path.abspath('libfast_v1.so')); new=fast.lib; st,d=pbf.load(sys.argv[1]); R=fast.Resp(st,(.4,),1); x=d['x'][:16].copy(); r=H.seeds(16,3)
for n,l in (('old',old),('new',new)):
    fast.lib=l; c=lambda: os.times().user; t=c(); R.run(d['coef'],float(d['c0']),x,r,ns=1,thin=4,eloc=False); a=c()-t; t=c(); R.run(d['coef'],float(d['c0']),x,r,ns=1,thin=4); b=c()-t; print(n,'cpu ms per sweep',a/64*1e3,'per energy',(b-a)/16*1e3)
