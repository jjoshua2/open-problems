# compression gate as in the official verifier (same 20 maps, same limits), on stored samples.  python3 screen.py RS COEF|p DIR
import sys, glob, math, numpy as np, eg
rs=float(sys.argv[1]); g=eg.load(rs)
try: g.layer(float(sys.argv[2])); c=g.coef()
except ValueError: z=np.load(sys.argv[2]); g.layer(1.5); c=np.zeros(eg.NF); c[:len(z['c'])]=z['c']; eg.setcoef(g,c,z['eta'] if 'eta' in z else None)
f=sorted(glob.glob(sys.argv[3]+'/b*.npz')); Z=[np.load(q) for q in f]; lp=np.concatenate([q['lp'] for q in Z]); keep=~((lp[4:]==lp[:-4]).any(0)); X=np.concatenate([q['X'] for q in Z])[:,keep].astype(float); T=X.shape[0]; pick=np.linspace(0,T-1,8).astype(int); X=X[pick]; k,C=X.shape[:2]
Y=np.array([[g.logpsi(x)[1] for x in r] for r in X]); n=g.n; L=g.L; rng=np.random.default_rng(5); eg.lib.logpsiy.restype=None
def lpy(Q): o=np.zeros(Q.shape[0]*Q.shape[1]); q=np.ascontiguousarray(Q.reshape(-1,2*n)); eg.lib.logpsiy(len(o),eg.P(q),eg.P(o)); o[o>1e299]=np.nan; return o.reshape(Q.shape[:2])
b0=lpy(Y); a=np.array([[g.logpsi(x)[0] for x in r] for r in X]); print('inverse check',np.nanmax(np.abs(a-b0)),'samples',b0.size)
maps=[('all',s) for s in (.98,.9,.7,.5)]+[('pair',s,*rng.choice(n,2,replace=False)) for s in (.5,.1) for _ in range(8)]; tests=len(maps)*3; slack=math.sqrt(math.log(60/1e-6)/(2*C)); top=math.log(20*32*C)+20; bad=0
for m in maps:
    R=Y.reshape(k,C,n,2).copy(); 
    if m[0]=='all': R=(R%L-L/2)*m[1]+L/2; J=2*n*math.log(m[1])
    else:
        i,j=m[2],m[3]; d=R[:,:,i]-R[:,:,j]; d-=L*np.round(d/L); R[:,:,i]=R[:,:,j]+m[1]*d; J=2*math.log(m[1])
    B=2*(lpy(R.reshape(k,C,-1))-b0)+J; nn=int(np.isnan(B).sum()); fr=[(B>=b).mean() for b in (2,5,10)]; fail=any(fr[q]>math.exp(-b)+slack for q,b in enumerate((2,5,10))) or np.nanmax(B)>top or nn>0; bad+=fail
    print(m[:2],'mean B %.1f max %.1f'%(np.nanmean(B),np.nanmax(B)),'fractions',np.round(fr,3),'not invertible',nn,'FAIL' if fail else 'ok')
print('maps failing',bad)
