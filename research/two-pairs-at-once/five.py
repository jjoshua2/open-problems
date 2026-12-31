"""five.py STATE.npz LINX.npz [c]: adds psi0 = (1 - c S^2) psi on the samples of linx.py; gain of X2 with and without psi0 in the space"""
import os,sys,json,numpy as np,scipy.linalg as sl; sys.path[:0]=[os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../qmbl-heg2d-pair-motion/train')]
from vmc import *; from engine import Engine, SpinZero
s=dict(np.load(sys.argv[1],allow_pickle=True)); A=np.load(sys.argv[2]); n=int(A['n']); u=1e6/n
c=make_cfg(**json.loads(str(s['cfg']))); p={k[2:]:np.asarray(v,float) for k,v in s.items() if k.startswith('p_')}; p=unflat(s['avg'],p,[str(k) for k in s['keys']])
E=Engine(c,p,'double'); Z=SpinZero(E,float(sys.argv[3]) if len(sys.argv)>3 else 1/6); x=A['x']; w=A['w']
l,sg=E.run(p,x,0)[:2]; l0,s0=Z.run(p,x,0)[:2]; r=np.exp(l0-l)*sg*s0; e0=np.concatenate([Z.energy(p,x[i:i+512])[0] for i in range(0,len(x),512)])
f=np.c_[A['f'],r]; h=np.c_[A['h'],r*e0]; N=len(w); np.savez(sys.argv[2][:-4]+'_five.npz',f=f,h=h,w=w,n=n)
def low(i,k,v0):
    W=w[i]/w[i].sum(); g,hh=f[i][:,k],h[i][:,k]; H=(g*W[:,None]).T@hh; S=(g*W[:,None]).T@g; H=(H+H.T)/2
    v,C=sl.eigh(H,S); q=np.array([v0[j] for j in k]); j=np.argmax(abs(C.T@S@q)); return v[j],C[:,j]/abs(C[0,j])
one=np.array([1.,1,1,0,0]); G=np.array_split(np.random.default_rng(0).permutation(N),16); al=np.arange(N)
T=np.c_[f[:,:3].sum(1),f[:,3],r]; TH=np.c_[h[:,:3].sum(1),h[:,3],r*e0]
def en(i,k):  # subspace of psi, X2, psi0
    W=w[i]/w[i].sum(); g,hh=T[i][:,k],TH[i][:,k]; H=(g*W[:,None]).T@hh; S=(g*W[:,None]).T@g; return sl.eigh((H+H.T)/2,S)[0][0]
print(N,'samples')
def show(name,F):
    v=F(al); J=np.array([F(np.setdiff1d(al,a)) for a in G]); print(f'{name:46s} {v*u:7.2f} +- {np.sqrt(15*J.var())*u:.2f}')
show('psi0 below psi',lambda i:en(i,[0])-en(i,[2]))
show('X2 added to psi',lambda i:en(i,[0])-en(i,[0,1]))
show('X2 added to psi and psi0 (free weights)',lambda i:en(i,[0,2])-en(i,[0,1,2]))
show('5 functions, X2 beyond the other four',lambda i:low(i,[0,1,2,4],one)[0]-low(i,[0,1,2,3,4],one)[0])
W=w/w.sum(); d=lambda a:a-W@a; q=d(f[:,3]);b=np.c_[d(f[:,0]),d(f[:,1]),d(f[:,2])]; sw=np.sqrt(W)[:,None]; P=lambda y:y-b@np.linalg.lstsq(b*sw,y*sw[:,0],rcond=None)[0]
a1,a2=P(q),P(d(r)); print('correlation of X2 and S^2 psi, both freed of B, pm, X:',(W@(a1*a2))/np.sqrt((W@a1**2)*(W@a2**2)))
