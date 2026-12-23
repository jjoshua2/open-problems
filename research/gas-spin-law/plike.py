"""Learn the spin law of a state from its samples. P(spins | positions) ~ |DuDd|^(2 alpha) exp(sum_{i<j} s_i s_j K(r_ij)).
Swap pseudo-likelihood: each up-down swap is a two-way choice, prob of the seen side 1/(1+exp(alpha F + dK)). Convex.
F: free-electron log ratio. Errors from independent chains (jackknife over 16 groups)."""
import sys,glob,os,numpy as np,core,spins as S
from scipy.optimize import minimize
def data(name,K=0,maxc=2560,centers=(1.2,1.9,2.7,3.6),tag='',X=None):
    if X is None: X=np.load(glob.glob(f'banks/{name}*{tag}.npz')[0])['x'].astype(float)
    inst=core.instance(name);B,T,n,d=X.shape;m=n//2;C=core.cell(inst);k=S.kset(C,m);Ci=np.linalg.inv(C)
    st=max(1,int(np.ceil(B*T/maxc)));X=X[:,::st];T=X.shape[1];rng=np.random.default_rng(0);out=[]
    for b in range(B):
        P=S.orb(X[b],k);rows=[]
        for t in range(T):
            F=S.allswaps(P[t],m)
            pick=rng.choice(m*m,min(m*m,200),replace=False);i,j=np.divmod(pick,m)
            col=[F[i,j]]
            if K:
                v=X[b,t][:,None]-X[b,t][None];f=v@Ci;v=(f-np.round(f))@C;r=np.linalg.norm(v,axis=-1);s=np.r_[np.ones(m),-np.ones(m)]
                for c,w in zip(centers[:K],(.35,.35,.45,.45)):
                    g=np.exp(-.5*((r-c)/w)**2);np.fill_diagonal(g,0);h=g@s   # field; swap up i, down j
                    a=i;b2=m+j;col.append(-2*h[a]+2*h[b2]-4*g[a,b2])          # change of sum_{pairs} s s g
            rows.append(np.stack(col,1))
        out.append(np.stack(rows))
    return np.array(out)   # chains, times, swaps, feats
def fit(Z):
    Y=Z.reshape(-1,Z.shape[-1])
    def f(p):
        e=np.clip(Y@p,-500,500);l=np.logaddexp(0,e);q=1/(1+np.exp(-e));return l.mean(),(q[:,None]*Y).mean(0)
    r=minimize(f,np.r_[1.,np.zeros(Y.shape[1]-1)],jac=True,method='BFGS');return r.x,r.fun
def run(name,K=0,**k):
    Z=data(name,K,**k);p,l=fit(Z);G=np.array_split(np.arange(len(Z)),16);J=np.array([fit(np.delete(Z,g,0))[0] for g in G]);e=np.sqrt(15/16*((J-J.mean(0))**2).sum(0));return p,e,l,Z
if __name__=='__main__':
    for name in sys.argv[2:]:
        for K in ([0,4] if sys.argv[1]=='both' else [int(sys.argv[1])]):
            p,e,l,Z=run(name,K);base=np.logaddexp(0,Z[...,0]).mean();print('%-36s K%d loss %.4f (alpha=1 %.4f, random .6931) alpha %.3f(%.3f) '%(name[:36],K,l,base,p[0],e[0])+' '.join('%+.3f(%.3f)'%z for z in zip(p[1:],e[1:])),flush=True)
