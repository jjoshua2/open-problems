# SPDX-License-Identifier: Apache-2.0
"""First variations in physical coordinates at zero duration and amplitude."""
from extend import cells
from kernel35 import *

def batch(k,a):
    n,r,up,L=box(k)
    x,u=positions(a,n)
    D=fields(x,np.zeros_like(u),n/26)[2]
    f=features(x,L,r)[0][:,ids]
    C=compact(x,k)[0]-contact(x,k)[0]
    # shortest periodic chord in units of rs
    dist=pair(x,L,up)[0].min(1)/r
    return np.column_stack([-dot(D.reshape(u.shape),u),f@spectral,f@reciprocal(r),C,dist])

def stats0(v):
    z=v.reshape(-1,5)
    a,b,c,d,e=z.T
    def var(x):return np.mean((x-x.mean())**2)
    def corr(x,y):return np.corrcoef(x,y)[0,1]
    def ratio(x,y):return var(x+y)/(var(x)+var(y))
    return np.array([corr(a,b),corr(a,c),ratio(a,b),ratio(a,c),corr(a,d),corr(b,d),corr(a+b,d)])

def run(k,folder):
    a=raw_data(k,folder)['rows']
    f=a.reshape(-1,a.shape[-1])
    z=np.vstack([batch(k,f[i:i+32]) for i in range(0,len(f),32)]).reshape(*a.shape[:2],5)
    np.savez_compressed('cache/'+k+'_'+folder+'_overlap.npz',z=z)
    val=stats0(z)
    jk=np.array([stats0(np.delete(z,j,axis=0)) for j in range(len(z))])
    err=jk.std(axis=0,ddof=1)*(len(z)-1)/np.sqrt(len(z))
    d=dict(zip(['motion_spectral','motion_reciprocal','spectral_ratio','reciprocal_ratio',
                'motion_carrier','spectral_carrier','sum_carrier'],np.column_stack([val,err])))
    d.update(min_distance=z[:,:,-1].min(),within_core=int((z[:,:,-1]<.08).sum()),
             within_quarter=int((z[:,:,-1]<.25).sum()))
    print(k,folder,np.round(val,3),d['within_core'],d['within_quarter'],flush=True)
    return d

if __name__=='__main__':
    save('overlap.json',{folder:{k:run(k,folder) for k in keys} for folder,keys in
        [('draws',development+new+test),('repeat',cells),('follow',cells[-1:])]})
