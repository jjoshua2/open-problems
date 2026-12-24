import sys,time,ctypes,numpy as np,pbf,fast,hubbf as H
st,d=pbf.load(sys.argv[1]); R=fast.Resp(st,(.4,),1); L=st.geo.L; x=d['x'][:16].copy(); r=H.seeds(16,3); L64=fast.lib; L32=ctypes.CDLL('./libfastf.so'); c,c0=d['coef'],float(d['c0']); R.run(c,c0,x,r,burn=2,eloc=False); o={}
for nm,lib in (('double',L64),('new double',ctypes.CDLL('./libf2double.so')),('new float',ctypes.CDLL('./libf2float.so'))):
    fast.lib=lib; y,q=x.copy(),r.copy(); t=time.time(); _,e,l,i=R.run(c,c0,y,q,ns=1,thin=0); t1=time.time(); y,q=x.copy(),r.copy(); _,_,_,i=R.run(c,c0,y,q,ns=1,thin=9,eloc=False); print(nm,'energy',round(t1-t,2),'9 sweeps',round(time.time()-t1,2),'drift',i[1]); o[nm]=(e[0],l[0])
for k in ('new double','new float'): print(k,'max |dE|/L',abs(o['double'][0]-o[k][0]).max()/L,'dlog',abs(o['double'][1]-o[k][1]).max())
