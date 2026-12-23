"""Charge structure factor smoothed in q (Gaussian width .12), errors over chains. Polarized against balanced."""
import sys,glob,numpy as np,core,spins as S
g=np.arange(1.,4.6,.25)
def one(name):
    X=np.load(glob.glob(f'banks/{name}*.npz')[0])['x'].astype(float);inst=core.instance(name);C=core.cell(inst);q=S.gvec(C,5.);k=np.linalg.norm(q,axis=1);B,T,n,d=X.shape
    c=S.sk(X.reshape(-1,n,d),None,q).reshape(B,T,-1).mean(1);f=np.arange(1.,4.6,.05);w=np.exp(-.5*((f[:,None]-k)/.12)**2);w/=w.sum(1,keepdims=1);y=c@w.T;m=y.mean(0);e=y.std(0)/B**.5;i=m.argmax();return f,m,e,(f[i],m[i],e[i])
for a,b in [x.split(',') for x in sys.argv[1:]]:
    r=[one(a),one(b)];d=(r[0][1]-r[1][1]);e=np.hypot(r[0][2],r[1][2]);s=(r[0][0]>1.)
    print(f'{a[:22]:24s} peak {r[0][3][1]:.3f}+-{r[0][3][2]:.3f} at {r[0][3][0]:.2f} | {b[:22]:24s} peak {r[1][3][1]:.3f}+-{r[1][3][2]:.3f} at {r[1][3][0]:.2f} | rms diff {np.sqrt(np.mean(d[s]**2)):.3f} (noise {np.sqrt(np.mean(e[s]**2)):.3f}), max diff {abs(d[s]).max():.3f} at {r[0][0][s][abs(d[s]).argmax()]:.2f}',flush=True)
