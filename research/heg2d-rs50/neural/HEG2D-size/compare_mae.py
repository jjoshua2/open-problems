# SPDX-License-Identifier: Apache-2.0
"""Shared reference and dependent contrasts. Descriptive independent-group jackknife."""
from density_path import projection,mat
from base import *
def summarize():
    ref=np.load('paths/long29.npz')['z']
    cases=[np.load(f'future/29_P_29_0_{r}_arms.npz')['z'][1:5].transpose(1,2,0,3) for r in [20,40]]
    def compute(ref,*cases):
        f=projection(ref)
        c=np.array([mat@np.array([np.sum(weights(b[:,:,0])*b[:,:,1]) for b in z.transpose(2,0,1,3)]) for z in cases])
        def error(tag):return np.abs(c-np.array([f[tag+str(r)] for r in [20,40]]))
        a,b=error('response'),error('fixed')
        return np.r_[a[:,:2].mean(),b[:,:2].mean(),(b-a)[:,:2].mean(),(b-a)[:,2:].mean(0),
                     np.log(c[0,2]/c[1,2])/np.log(2)]
    batches=[ref]+cases
    mean=compute(*batches)
    variance=0
    for j,x in enumerate(batches):
        jk=np.array([compute(*batches[:j],np.delete(x,i,0),*batches[j+1:]) for i in range(len(x))])
        variance+=np.var(jk,axis=0,ddof=1)*(len(x)-1)**2/len(x)
    keys=['response_MA','fixed_MA','advantage_MA','advantage_I','advantage_G','alpha_20_40']
    return dict(zip(keys,np.column_stack([mean,np.sqrt(variance)]),strict=True))

if __name__=='__main__':save('comparison.json',summarize())
