# SPDX-License-Identifier: Apache-2.0
from radial_coupled import *
def read(s):
    z=np.load(here/f'metric{s}.npz')
    return tuple(z[k] for k in ['a','H','V'])
def restrict(name):
    spin=np.arange(M)>=M//2
    cross=spin[I]|spin[J]
    zero=np.zeros_like(cross)
    sub=dict(charge=np.r_[~spin,~cross,~spin],spin=np.r_[spin,cross,spin],
             two=np.r_[~spin,zero,~spin],pair=np.r_[~spin|spin,zero,~spin|spin],
             fixed=np.arange(P+M)<P,full=np.ones(P+M,bool),
             angular=np.r_[~spin|spin,spin[I]==spin[J],~spin|spin])
    return sub[name]
def fit_metric(rows,name,ridge,trust=0.):
    a,h,v=map(lambda c: np.mean(c,axis=0),zip(*rows))
    pick=restrict(name)
    reg=ridge*np.diag(np.maximum(.01,h.diagonal()))+trust*v
    Z=(h+reg)[pick][:,pick]
    w,U=np.linalg.eigh(Z)
    t=np.zeros_like(a)
    t[pick]=-U@((U.T@a[pick])/np.maximum(w,1e-4))
    return t
def cv(rows,name,ridge,trust=0.):
    vals=[]
    for j,(a,h,v) in enumerate(rows):
        t=fit_metric(rows[:j]+rows[j+1:],name,ridge,trust)
        vals.append((a@t+.5*t@h@t,np.sqrt(t@v@t),sum(abs(t[P:]))))
    return np.array(vals)
if __name__=='__main__':
    rows=list(map(read,train))
    for name in ['two','pair','charge','spin','fixed','angular','full']:
        for reg in [.1,.01,.001,.0001]:
            pred=cv(rows,name,reg)
            t=fit_metric(rows,name,reg)
            print(name,reg,np.round(pred.mean(0),3),np.round(pred[:,0],3),np.round(t[P:],2),flush=True)
