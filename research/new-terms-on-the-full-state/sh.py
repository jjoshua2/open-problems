"""sh.py STATE.npz SAMPLES.npz OUT.npz MAX d1,d2,..: one electron displaced in the finished state, A_d = sum_i mean over +-x,+-y of psi(x_i + d), d in units of rs: a momentum filter sum_i f(p_i) on psi, moves the zeros.
Columns: 0 psi, then per d: A_d, then per star (3) plain factors on opposite and like pairs. Kinetic energy at displaced places from the engine, potential from x."""
import os,sys,json,time,numpy as np; sys.path[:0]=[__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../../qmbl-heg2d-pair-motion/train')]
from vmc import *; from engine import Engine
s=dict(np.load(sys.argv[1],allow_pickle=True)); c=make_cfg(**json.loads(str(s['cfg']))); p={k[2:]:np.asarray(v,float) for k,v in s.items() if k.startswith('p_')}; p=unflat(s['avg'],p,[str(k) for k in s['keys']])
A=np.load(sys.argv[2]); m=int(sys.argv[4]); d=[float(v)*c.rs for v in sys.argv[5].split(',')]; x=A['x'][:m]; w=A['w'][:m]; n=c.n; nu=c.nup; E=Engine(c,p,'double'); L=float(c.L*c.rs)
S=[np.zeros(2*n)]
for q in d:
    for i in range(n):
        for a in range(2):
            for t in (1,-1): v=np.zeros(2*n); v[2*i+a]=t*q; S.append(v)
S=np.array(S); I=[(a,b) for a in range(-6,7) for b in range(-6,7)]; R=sorted({a*a+b*b for a,b in I}-{0})[:3]; St=[2*np.pi/L*np.array([v for v in I if v[0]**2+v[1]**2==r]) for r in R]
iu,jd=[v.ravel() for v in np.meshgrid(np.arange(nu),np.arange(nu,n),indexing='ij')]; li,lj=[np.concatenate(v) for v in zip(*[(a+o,b+o) for o in (0,nu) for a,b in [np.triu_indices(nu,1)]])]
F=[];H=[];t0=time.time()
for a in range(0,len(x),16):
    X=x[a:a+16]; M=len(X); y=(X[:,None]+S).reshape(-1,2*n); l,sg=[v.reshape(M,-1) for v in E.run(p,y,0)[:2]]; e=E.energy(p,y); kin=(e[3]+e[4]).reshape(M,-1); e0=e[0].reshape(M,-1)[:,0]; V=e0-kin[:,0]
    q=sg*sg[:,:1]*np.exp(l-l[:,:1]); hq=q*(kin+V[:,None]); f=[np.ones(M)]; h=[e0]
    for j in range(len(d)): k=slice(1+4*n*j,1+4*n*(j+1)); f.append(q[:,k].sum(1)/4); h.append(hq[:,k].sum(1)/4)
    g=E.run(p,X,1)[2].reshape(M,n,2); r=X.reshape(M,n,2)
    for Q in St:
        for i,j in ((iu,jd),(li,lj)):
            t=(r[:,i]-r[:,j])@Q.T; G=np.cos(t).mean(-1); D=-(np.sin(t)[...,None]*Q).mean(-2); P=-(np.cos(t)*(Q**2).sum(1)).mean(-1); f.append(G.sum(1)); h.append(G.sum(1)*e0-P.sum(1)-(D*(g[:,i]-g[:,j])).sum((1,2)))
    F.append(np.stack(f,1));H.append(np.stack(h,1))
    if a%512==0: print(a,round(time.time()-t0),flush=True)
np.savez(sys.argv[3],f=np.concatenate(F),h=np.concatenate(H),w=w,n=n,nd=len(d))
