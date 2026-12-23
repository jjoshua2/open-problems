"""samples of the #118 anchor (sum of both spin orders) and the 44 basis functions on them. usage: ablate.py out chunks seed"""
import sys,os,time,numpy as np,sbf
out,n,seed=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); s=sbf.load118(); a=sbf.load118(response=False); f=out+'.npz'
if os.path.exists(f): d=dict(np.load(f)); x,r=d['x'],d['rng']; F,H,X=list(d['F']),list(d['H']),list(d['X'])
else: x=sbf.random_conf(s.geo,256,42,seed); r=sbf.seeds(256,seed); a.run(x,r,burn=200,eloc=False); F,H,X=[],[],[]
while len(F)<n:
    t=time.time(); oc,_,_,_=a.run(x,r,ns=1,thin=4,eloc=False); p,h,l=s.basis(oc[0]); F.append(p); H.append(h); X.append(oc[0]); np.savez(out+'.tmp.npz',F=F,H=H,X=X,x=x,rng=r); os.replace(out+'.tmp.npz',f); b=p[:,0]+p[:,22]; print(len(F),time.time()-t,((h[:,0]+h[:,22])/b).mean()/96,flush=True)
