import numpy as np,pbf,loc,fast,time,hubbf as H
st,d=pbf.load('r1_avg.npz'); x=d['x'][:32].copy()
def check(rmax,coef,c0):
    A=loc.Resp(st,(.4,),rmax); B=fast.Resp(st,(.4,),rmax); rn=H.seeds(32,1); y=x.copy(); t=time.time(); oc,oe,ol,info=B.run(coef,c0,y,rn,burn=2,ns=1,thin=1); dt=time.time()-t; z=oc[0].copy(); t=time.time(); _,e2,l2,_=A.run(coef,c0,z,rn.copy(),burn=0,ns=1,thin=0); d2=time.time()-t; print('rmax',rmax,'E',abs(oe-e2).max(),'log',np.ptp(ol-l2),abs(ol-l2).max(),'acc, drift',info,'time',dt,d2)
    t=time.time(); B.run(coef,c0,y,rn,ns=2,thin=1); a=time.time()-t; t=time.time(); B.run(coef,c0,y,rn,ns=2,thin=1,eloc=False); b=time.time()-t; print('  ms per sample per core: energy',(a-b)/64*4e3,'sweep',b/64*4e3)
z=np.load('c1.npz'); check(2,z['coef'],float(z['c0'])); c=z['coef'].reshape(4,6,128)[:,:3].copy().ravel(); check(1,c,float(z['c0']))
