"""ex.py STATE.npz SAMPLES.npz(x,w) OUT.npz [stars] [max samples]: exchanges with a weight that depends on the distance, sum_ij g(r_ij) psi(i and j exchanged), g = cosines of the shortest waves.
Functions over psi and H on them, true local energies: 0 psi, 1 all exchanges with weight 1, then per star: exchanged, plain factor on opposite pairs, plain factor on like pairs."""
import os,sys,json,time,numpy as np; sys.path[:0]=[__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../../qmbl-heg2d-pair-motion/train')]
from vmc import *; from engine import Engine, SpinZero
s=dict(np.load(sys.argv[1],allow_pickle=True)); c=make_cfg(**json.loads(str(s['cfg']))); p={k[2:]:np.asarray(v,float) for k,v in s.items() if k.startswith('p_')}
p=unflat(s['avg'],p,[str(k) for k in s['keys']]) if 'avg' in s else p
A=np.load(sys.argv[2]); K=int(sys.argv[4]) if len(sys.argv)>4 else 8; m=int(sys.argv[5]) if len(sys.argv)>5 else 10**9; x=A['x'][:m]; w=A['w'][:m]; n=c.n; nu=c.nup
E=Engine(c,p,'double'); Z=SpinZero(E,0.); order=Z.order; L=float(c.L*c.rs)
I=[(a,b) for a in range(-6,7) for b in range(-6,7)]; R=sorted({a*a+b*b for a,b in I}-{0})[:K]; St=[2*np.pi/L*np.array([v for v in I if v[0]**2+v[1]**2==r]) for r in R]
iu,jd=[v.ravel() for v in np.meshgrid(np.arange(nu),np.arange(nu,n),indexing='ij')]; li,lj=[np.concatenate(v) for v in zip(*[(a+o,b+o) for o in (0,nu) for a,b in [np.triu_indices(nu,1)]])]
def g3(d):  # values, gradients, laplacians per star
    o=[]
    for q in St: t=d@q.T; o.append((np.cos(t).mean(-1),-(np.sin(t)[...,None]*q).mean(-2),-(np.cos(t)*(q**2).sum(1)).mean(-1)))
    return o
F=[];H=[]; t0=time.time()
for a in range(0,len(x),32):
    X=x[a:a+32]; M=len(X); y=Z.places(X); l,sg,g=E.run(p,y,1)[:3]; l=l.reshape(M,-1); sg=sg.reshape(M,-1); q=sg*sg[:,:1]*np.exp(l-l[:,:1])
    e=E.energy(p,y)[0].reshape(M,-1); g=np.take_along_axis(g.reshape(M,-1,n,2),np.broadcast_to(order[None,:,:,None],(M,len(order),n,2)),2); r=X.reshape(M,n,2)
    f=[np.ones(M),q[:,1:].sum(1)]; h=[e[:,0],(q*e)[:,1:].sum(1)]
    kk=np.arange(len(iu)); gx=g[:,1+kk,iu]-g[:,1+kk,jd]; g0=g[:,0]
    u=g3(r[:,iu]-r[:,jd]); v=g3(r[:,li]-r[:,lj])
    for (G,D,P),(G2,D2,P2) in zip(u,v):
        f.append((q[:,1:]*G).sum(1)); h.append((q[:,1:]*(G*e[:,1:]-P-(D*gx).sum(-1))).sum(1))
        f.append(G.sum(1)); h.append(G.sum(1)*e[:,0]-P.sum(1)-(D*(g0[:,iu]-g0[:,jd])).sum((1,2)))
        f.append(G2.sum(1)); h.append(G2.sum(1)*e[:,0]-P2.sum(1)-(D2*(g0[:,li]-g0[:,lj])).sum((1,2)))
    F.append(np.stack(f,1)); H.append(np.stack(h,1))
    if a%1024==0: print(a,round(time.time()-t0),flush=True)
np.savez(sys.argv[3],f=np.concatenate(F),h=np.concatenate(H),w=w,n=n,R=R)
