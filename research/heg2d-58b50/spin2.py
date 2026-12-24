# <S^2> of a layer state from stored walkers: python s2k.py CELL COEF RUN_DIR NCONF
import sys,glob;sys.path.insert(0,'/home/user/r58/k')
import numpy as np,eg
name,cf,rd,per=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]);g=eg.load(name);c,eta=eg.coefs(g,name,cf)
F=sorted(glob.glob(rd+'/b*.npz'));X=np.concatenate([np.load(q)['X'] for q in F]).astype(float);T,W=X.shape[:2];R=max(1,per//W);t=np.linspace(0,T-1,R).astype(int);x=np.ascontiguousarray(X[t]);v=np.zeros(R*W);bad=np.zeros(R*W)
eg.lib.spin2.restype=None;eg.lib.spin2(R*W,eg.P(x),eg.P(v),eg.P(bad));q=v.reshape(R,W).mean(0)
print(f'{name} {cf.split("/")[-1]} <S^2> = {v.mean():.2f} +- {q.std(ddof=1)/W**.5:.2f} median {np.median(v):.2f} sd {v.std():.1f} n {len(v)} walkers {W} map mismatch {bad.sum()}',flush=True)
