# SPDX-License-Identifier: Apache-2.0
from analyze import *
from report import gain
def cap_row(i):
    path=Path('../HEG2D-repair')
    d=np.load(path/'cap.npz')
    e=d['e']+d['f'][:,:,0,1:].sum(-1)
    z=np.load(path/'cap_motion.npz')['z'][:,:,i] if i<2 else np.load(f'archive/cap_{i}.npz')['z']
    K=np.empty((*e.shape,4,4))
    j,k=np.triu_indices(4)
    K[:,:,j,k]=K[:,:,k,j]=z[:,:,10:]
    return 50,(z[:,:,0],z[:,:,1],z[:,:,2:6],z[:,:,6:10],K),np.stack([np.zeros_like(e),e],axis=-1)

def scan(key):
    out={}
    rows=[cap_row(i) if key=='cap' else case(key,i) for i in range(4)]
    cut=len(rows[0][2])//2
    def test(r,x):return stats(evaluate(tuple(z[cut:] for z in r),x))
    old=test(rows[1][1],spectral)
    b=stats(rows[1][2][cut:])
    for t,(rs,row,base) in zip(durations,rows):
        coef=solve(tuple(z[:cut] for z in row))
        v=test(row,coef)
        u=test(row,spectral)
        out[str(t)]=dict(coefficients=coef.tolist(),energy=v[0],ess=v[3],chain=v[5],
                         vs_base=gain(v,b),vs_unit=gain(v,old),vs_spectral=gain(v,u),
                         spectral_length=gain(u,old))
        print(key,t,coef.round(3),'ESS %.3f vs base %+.2f±%.2f vs unit spec %+.2f±%.2f vs matched spec %+.2f±%.2f'%(v[3],*gain(v,b),*gain(v,old),*gain(v,u)))
    return out

if __name__=='__main__':
    save('pathscan.json',{k:scan(k) for k in ['cap']+[f'n{rs}_{s}' for rs in densities for s in [.5,1.]]})
