"""Can short-range spin and charge counts cheaply correct the existing state?"""
import sys
import numpy as np
from direct_stats import parts,ingredients
from analyze import save,vectors,paired
from joint import kernel,cost,local,contrast
from bridge_stats import read,STRIPES,weights

def child(X,r,m):
    Y=X[r,np.arange(X.shape[1])].copy()
    y=Y.reshape(-1,X.shape[-1])
    k=np.arange(len(y))
    i,j,b=m[...,2:5].reshape(-1,3).T
    assert np.all(y[k,i]&b) and not np.any(y[k,j]&b)
    y[k,i]^=b;y[k,j]^=b
    return Y

def features(X):
    t=X.reshape(-1,6,X.shape[-1]//6)
    up=t&1;dn=t>>1
    spin=up-dn;q=up+dn-1
    h=q<0;d=q>0
    fields={'D':d}
    def roll(v,a,b):return np.roll(v,(a,b),axis=(1,2))
    for name,a,b in [('x',1,0),('y',0,1),('diag',1,1),('diag2',1,-1),('xx',2,0),('yy',0,2)]:
        for key,v in [('spin',spin),('charge',q),('pair',q*q)]:
            s=key+'_'+('diag' if name=='diag2' else name)
            fields[s]=fields.get(s,0)+v*roll(v,a,b)
    def neighbors(v):
        return sum(roll(v,a,b) for a,b in [(1,0),(-1,0),(0,1),(0,-1)])
    adj=neighbors(spin)
    for label,v in [('D',d),('hole',h)]:
        fields[label+'_isolated']=v&(neighbors((h if label=='D' else d)*1)==0)
        fields[label+'_adj']=v*adj**2
        fields[label+'_corner']=v*(roll(spin,1,0)+roll(spin,-1,0))*(roll(spin,0,1)+roll(spin,0,-1))
    fields['cross']=spin*adj*neighbors(q)
    fields['plaquette']=spin*roll(spin,0,1)*roll(spin,1,0)*roll(spin,1,1)
    z=np.stack([v.sum((1,2)) for v in fields.values()],-1).astype(float)
    return list(fields),z.reshape(*X.shape[:-1],-1)

def train(ly):
    d=parts(ly)
    name,G=features(d['X']);_,Y=features(child(d['X'],d['rows'],d['m']))
    e,h,j,w=ingredients(ly,d)
    Y=G[j]-Y
    M=G.mean((0,1));G=G-M
    a=(e-e.mean()).ravel()
    def sq(x,v):
        x=x.reshape(-1,len(name))
        return x.T@(x*v.ravel()[:,None])/e.size
    grad=G.reshape(-1,len(name)).T@a/e.size
    # Weight the absolute edge cost and damp directions with large amplitude fluctuations.
    A=sq(G,a)+sq(Y,.75*abs(w)+.25*w)
    return name,M,grad,A,sq(G,np.ones_like(a))

def fit():
    a,b=train(16),train(32)
    assert a[0]==b[0]
    g,H,Q=[(a[i]+b[i])/2 for i in (2,3,4)]
    # Fixed ridge per variance and per feature. No holdout fields in this step.
    R=H+.02*Q+.02*np.diag(np.diag(Q))
    assert np.linalg.eigvalsh(R).min()>0
    c=np.linalg.solve(R,-g)
    print('training predicted quadratic gain',-c@g,'rms',np.sqrt(c@Q@c))
    save('motif_fit.csv',[dict(feature=k,center16=i,center32=j,coefficient=t)
        for k,i,j,t in zip(a[0],a[1],b[1],c)])
    return c,{16:a[1],32:b[1]}

def test(ly,tag,c,M):
    sets=['bridge','rep'] if tag=='pool' else [tag]
    x,y,r,m=[np.concatenate(t,1) for t in zip(*[read(ly,s=='rep') for s in sets])]
    X=np.concatenate([np.concatenate([np.load(f'{s}{ly}_part{i}.npz')['X'] for i in range(4)]) for s in sets],1)
    def step(X):
        z=(features(X)[1]-M)@c
        return (1+.10*np.tanh(z/.10))[...,None]
    f=step(X);fy=step(child(X,r,m))
    for name in ('eight','three','one'):
        k=kernel(x,y,r,m,ly,STRIPES[name])
        b=local(k,ly,0.)*weights(x)
        v=cost(k,f,fy)*weights(x)
        ans=paired(np.concatenate((b[...,:2],v),-1))
        print(ly,tag,name,*[round(1e6*ans[k],2) for k in ('delta','delta_se','unsigned_delta','unsigned_se')])
        yield dict(ly=ly,run=tag,state=name,**ans)

if __name__=='__main__':
    c,m=fit()
    if '--fit' not in sys.argv:
        save('motif_test.csv',[row for ly,tag in [(16,'bridge'),(16,'rep'),(16,'pool'),(32,'bridge')]
                               for row in test(ly,tag,c,m[ly])])
