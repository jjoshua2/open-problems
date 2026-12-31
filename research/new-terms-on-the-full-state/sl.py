"""sl.py STATE.npz SAMPLES.npz OUT.npz MAX [M]: all up electrons slide against the down ones, psi(x_up + d, x_dn), d on an M x M grid of the cell. Fourier sums over d are the parts of psi in which the up electrons
have total momentum q. Columns: psi, then the parts for the shells |q|^2 = 1, 2, 4, 5, 8 (the part q = 0 is the rest)."""
import sys,json,time,numpy as np; sys.path[:0]=[__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../../qmbl-heg2d-pair-motion/train')]
from vmc import *; from engine import Engine
s=dict(np.load(sys.argv[1],allow_pickle=True)); c=make_cfg(**json.loads(str(s['cfg']))); p={k[2:]:np.asarray(v,float) for k,v in s.items() if k.startswith('p_')}; p=unflat(s['avg'],p,[str(k) for k in s['keys']])
A=np.load(sys.argv[2]); m=int(sys.argv[4]); g=int(sys.argv[5]) if len(sys.argv)>5 else 6; x=A['x'][:m]; w=A['w'][:m]; n=c.n; E=Engine(c,p,'double'); L=float(c.L*c.rs)
D=np.array([(a,b) for a in range(g) for b in range(g)]); S=np.zeros((g*g,n,2)); S[:,:c.nup]=D[:,None]*L/g; S=S.reshape(g*g,-1); Q=np.array([(a,b) for a in range(-(g//2),g//2+1) for b in range(-(g//2),g//2+1) if abs(a)<g/2 and abs(b)<g/2]); sh=(Q**2).sum(1)
C=np.array([np.cos(2*np.pi/g*(Q[sh==r]@D.T)).sum(0)/g**2 for r in (1,2,4,5,8)]); F=[];H=[];t0=time.time()
for a in range(0,len(x),64):
    X=x[a:a+64]; M=len(X); y=(X[:,None]+S).reshape(-1,2*n); l,sg=[v.reshape(M,-1) for v in E.run(p,y,0)[:2]]; e=E.energy(p,y); kin=(e[3]+e[4]).reshape(M,-1); e0=e[0].reshape(M,-1)[:,0]; V=e0-kin[:,0]
    q=sg*sg[:,:1]*np.exp(l-l[:,:1]); hq=q*(kin+V[:,None]); F.append(np.c_[np.ones(M),q@C.T]); H.append(np.c_[e0,hq@C.T])
np.savez(sys.argv[3],f=np.concatenate(F),h=np.concatenate(H),w=w,n=n); print(len(x),round(time.time()-t0),'s')
