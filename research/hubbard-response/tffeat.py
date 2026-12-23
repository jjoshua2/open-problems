import numpy as np,pbf,loc,fast,time
st,d=pbf.load('final.npz'); x=d['x'][:8]; A=loc.Resp(st,(.4,),1); B=fast.Resp(st,(.4,),1); f,h,e,_=A.feat(x); t=time.time(); g,k,e2=B.feat(x); print(abs(f-g).max(),abs(h-k).max()/abs(h).max(),abs(e-e2).max(),(time.time()-t)/8*4)
