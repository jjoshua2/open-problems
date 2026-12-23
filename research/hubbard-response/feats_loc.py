"""features of the two-body response on samples of the anchor. usage: feats.py state out chunks seed taus...; resumable (one file per chunk of 512)"""
import sys,os,time,numpy as np,pbf,loc as resp,hubbf as H
st,_=pbf.load(sys.argv[1]); out,n,seed=sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); taus=tuple(map(float,sys.argv[5:])) or (0.,.4); R=resp.Resp(st,taus); nc=128; ck=out+'_chain.npz'; done=0
if os.path.exists(ck): d=dict(np.load(ck)); x,r,done=d['x'],d['rng'],int(d['done'])
else: r=H.seeds(nc,seed); x=H.random_conf(st.geo.lat,nc,*st.N,seed); st.run(x,r,seeded=False,burn=200,single=True,eloc=False)
while done<n:
    t=time.time(); oc,_,_,_=st.run(x,r,ns=4,thin=3,single=True,eloc=False); c=oc.reshape(-1,st.geo.L); f,fh,e,l=R.feat(c); np.savez(f'{out}_{done}.tmp.npz',f=f,fh=fh,e=e,x=c,taus=taus); os.replace(f'{out}_{done}.tmp.npz',f'{out}_{done}.npz'); done+=1; np.savez(ck,x=x,rng=r,done=done); print(done,round(time.time()-t,1),e.mean()/st.geo.L,flush=True)
