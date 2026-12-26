"""A zero-mean energy control from Hermiticity. Fit on 16 training chains only."""
import numpy as np
from analyze import save
from action_report import stored

def observations(a):
    h,b=a[...,1,:],a[...,0,:]
    e=h[...,0]
    x=h[...,1:]-b[...,1:]*e[...,None]
    return e,x

def train(a):
    e,x=observations(a)
    y=(e-e.mean()).ravel()
    X=x.reshape(-1,x.shape[-1])
    z=(X-X.mean(0))/X.std(0)
    g=z.T@y
    G=z.T@z
    c=np.zeros(7);c[2]=g[2]/G[2,2]
    d=np.linalg.solve(G+.05*len(z)*np.eye(7),g)
    return {'scalar':c/X.std(0),'ridge':d/X.std(0)}

def evaluate(a,tag,fit):
    e,x=observations(a)
    def se(m):return m.mean(0).std(ddof=1)/np.sqrt(m.shape[1])
    for name,c in fit.items():
        h=x@c
        v=e-h
        ratio=(se(v)/se(e))**2
        row=dict(tag=tag,fit=name,rows=e.shape[0],chains=e.shape[1],
                 raw=e.mean(),se=se(e),corrected=v.mean(),corrected_se=se(v),
                 shift=-h.mean(),shift_se=se(h),variance_ratio_rows=v.var()/e.var(),
                 variance_ratio_chains=ratio)
        print(tag,name,'row and chain variance ratio, shift and SE (millionths)',
             np.round([v.var()/e.var(),ratio,-1e6*h.mean(),1e6*se(h)],4))
        yield row

if __name__=='__main__':
    a,b=np.split(stored(16),2,axis=1)
    c=stored(32)
    fit=train(a)
    save('action_control_coeff.csv',[dict(name=k,**{'c'+str(i+1):v for i,v in enumerate(t)}) for k,t in fit.items()])
    save('action_control.csv',[r for data,tag in [(a,'train16'),(b,'test16'),(c,'test32')] for r in evaluate(data,tag,fit)])
