# SPDX-License-Identifier: Apache-2.0
"""Project the local tangent of each carrier onto all four contrasts."""
from kernel35 import *
import tangent
from audit import terms

labels=['map','amplitude','interaction','both']
mat=np.array([[terms[j].get(i,0) for i in range(1,5)] for j in labels])
paths=['positive','negative','minimal']
def dirs(x,k):
    return [tuple((a+b+c)*.5 for a,b,c in zip(radial_j(x,k),planes(x,k),fn(x,k)))
            for fn in [contact,negative,compact]]

def vector(z):
    result=[]
    for a in z.transpose(2,0,1,3):
        w=weights(a[:,:,0])
        e=a[:,:,1]
        m=(w*e).sum()
        dl,de=np.split(a[:,:,2:],2,axis=-1)
        d=np.einsum('ij,ijk->k',w,de+(e-m)[:,:,None]*dl)
        result.append(np.r_[m,d[:2].sum()+d[2:]])
    contrast=mat@np.array(result)
    obs=contrast[:,0]
    slope=contrast[:,1:]
    alpha=-slope[2]/obs[2]
    normalized=(slope+obs[:,None]*alpha)/obs[2]
    # The last entry isolates the change of slope between two equal-contact paths.
    return np.r_[obs,alpha,slope.T.ravel(),normalized.T.ravel(),slope[:,2]-slope[:,0]]

def result(k,z):
    val=vector(z)
    loo=np.array([vector(np.delete(z,i,0)) for i in range(len(z))])
    err=loo.std(axis=0,ddof=1)*(len(z)-1)/np.sqrt(len(z))
    names=labels+['alpha_'+p for p in paths]+[tag+'_'+p+'_'+j for tag in ['slope','ratio'] for p in paths for j in labels]+['difference_'+j for j in labels]
    d=dict(zip(names,np.column_stack([val,err]),strict=True))
    print(k,np.round(val[:7],3),'minimal minus positive',np.round(np.array([val[-4:],err[-4:]]),2),flush=True)
    return d

def run(k):
    raw=raw_data(k)['rows']
    f=raw.reshape(-1,raw.shape[-1])
    prev=tangent.directions
    try:
        tangent.directions=dirs
        z=np.vstack([tangent.batch(k,f[i:i+32],i==0) for i in range(0,len(f),32)]).reshape(*raw.shape[:2],4,-1)
    finally:
        tangent.directions=prev
    np.savez_compressed('cache/'+k+'_paths.npz',z=z)
    return result(k,z)

if __name__=='__main__':
    save('paths.json',{k:run(k) for k in development[:3]+new+test})
