# SPDX-License-Identifier: Apache-2.0
"""Search additional injective compression maps for failures with a volume penalty."""
from audit import *
from results import replicas
def tests(label):
    s=key_for(label)
    n,rs,L=dims(s)
    up=int(s.split('_')[2])
    if label in test+replicas:
        a=np.load('models/'+s+'/params.npz')
        x=np.load('archive/'+s+'.npz')['point'][:,2:2+2*n].reshape(4,n,2)
    else:a,x=data(label)
    assert x.min()>=0 and x.max()<=1
    def values(z):
        v,w=sjb(z,s,a,True)
        return np.array([v,v+(cap(w)-w).sum(axis=1)])
    base=values(x)
    t=np.array([.5,.32,.22,.16,.12,.09,.06])
    selector=np.arange(n)
    result={}
    for name,mask,axis in [('stripe',selector<n,1),('half',selector%2==0,2),
                           ('quarter',selector%4==0,2),('two',selector<n,2),
                           ('spin',selector<up,2)]:
        if name=='spin' and up==n:continue
        center=np.full((1,1,n,2),.5)
        if name=='two':center[0,0,:,0]=np.where(selector%2==0,.25,.75)
        y=np.broadcast_to(x,(len(t),*x.shape)).copy()
        y[:,:,mask,:axis]=((x[None]-center)*t[:,None,None,None]+center)[:,:,mask,:axis]
        val=values(y.reshape(-1,n,2)).reshape(2,len(t),len(x))
        z=2*(val-base[:,None])+axis*mask.sum()*np.log(t[None,:,None])
        result[name]=z.max((1,2)).tolist()
    return result
if __name__=='__main__':
    out={k:tests(k) for k in old+list(SELECTED)+test+replicas}
    for k,r in out.items():print(k,np.round(np.max(list(r.values()),axis=0),2),flush=True)
    save('shapes.json',out)
