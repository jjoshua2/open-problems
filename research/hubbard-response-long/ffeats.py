"""features with the fast engine, nearest neighbours only. usage: ffeats.py state out chunks seed; resumable, 512 samples a chunk"""
import sys,os,time,numpy as np,pbf,fast_o as fast,hubbf as H
st,d=pbf.load(sys.argv[1]); out,n,seed=sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); R=fast.Resp(st,(.4,),1); L=st.geo.L; nc=128; ck=out+'_chain.npz'; done=0
if os.path.exists(ck): z=dict(np.load(ck)); x,r,done=z['x'],z['rng'],int(z['done'])
else: r=H.seeds(nc,seed); x=H.random_conf(st.geo.lat,nc,*st.N,seed); st.run(x,r,seeded=False,burn=300,single=True,eloc=False)
while done<n:
    t=time.time(); oc,_,_,_=st.run(x,r,ns=4,thin=3,single=True,eloc=False); c=oc.reshape(-1,L); f,h,e=R.feat(c); np.savez(f'{out}_{done}.tmp.npz',f=f,fh=h,e=e,x=c,taus=[.4]); os.replace(f'{out}_{done}.tmp.npz',f'{out}_{done}.npz'); done+=1; np.savez(ck,x=x,rng=r,done=done); print(done,round(time.time()-t,1),e.mean()/L,flush=True)
