"""fix57.py: fixtures for `op_verify.py compare-evaluators`: 8 recorded samples of each full run with the values that run used, and 4 random configurations with a cluster of 9 electrons squeezed to 0.6 of its size (compiled code only)."""
import sys,os,glob,json,numpy as np
r=sys.argv[1];H='/home/claude/cr57/';W=f'/home/claude/rl/w57p{r}/';sys.path[:0]=[H+'train',H]
from engine import Engine
inst=json.load(open(f'/home/claude/qmbl/data/HEG2D/square_57_P_57_0_{r}.json'));p={k:np.asarray(v) for k,v in np.load(W+'params.npz').items()}
E=Engine(inst,p,'double');rng=np.random.default_rng(7);X,L,T=[],[],[];n,L0,rs=E.n,E.cell.box,E.rs
for b in(W+'score1.json.blocks',W+'score2.json.blocks'):
    S=sorted(s for s in glob.glob(b+'/smp_*.npz') if 'tmp' not in s);B=sorted(b+'/'+f for f in os.listdir(b) if f[0]=='0' and 'tmp' not in f);assert len(S)==512 and len(B)==128,(len(S),len(B))
    for k in np.linspace(0,511,8).astype(int):
        d=np.load(S[k]);ch=int(rng.integers(128));X.append(d['x'][ch]);L.append(d['la'][ch]);T.append(np.load(B[k//32*8+ch//16])['tl'][ch%16*32+k%32])
X=np.array(X);l0,s=E.run(p,X,0)[:2];print('recorded log|psi| against the compiled code now',np.abs(l0-np.array(L)).max())
def kin(x): _,_,_,l,g=E.energy(p,x);return -0.5*(l+g)/rs**2
print('recorded kinetic energy against the compiled code now',np.abs(kin(X)-np.array(T)).max())
box=np.asarray(L0)*rs;Y=rng.uniform(size=(4,n,2))*box
for y in Y:
    o=y[0].copy();q=(y-o+box/2)%box-box/2;i=np.argsort((q**2).sum(1))[:9];y[i]=o+.6*q[i]
Y=Y.reshape(4,-1);l2,s2=E.run(p,Y,0)[:2]
np.savez(W+'cmp.npz',x=np.concatenate([X,Y]),logpsi=np.concatenate([L,l2])+1j*np.pi*(np.concatenate([s,s2])<0),kinetic=np.concatenate([T,kin(Y)]));print(len(X)+4,'configurations')
