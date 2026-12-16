# SPDX-License-Identifier: Apache-2.0
"""Evaluate the extrapolations for each initialization and each time half."""
from calibrate import row
from report import np,terms,save,stats,gain,evaluate,blocks
def group(key):
    r,ids,label=row(key)
    d=np.load(key+'.npz')
    e=d['e']+d['gain']*d['f'][:,:,0,1:].sum(-1)
    base=np.stack([np.zeros_like(e),e],axis=-1)
    out={}
    for name,sl in [('all',np.s_[:,:]),('spread',np.s_[::2]),('compressed',np.s_[1::2]),('first',np.s_[:,:120]),('last',np.s_[:,120:])]:
        values={k:stats(evaluate(tuple(v[sl] for v in r),a[ids])) for k,a in terms(label).items()}
        m=values['spectral']
        se=max(blocks(m[1]),np.std(m[2],ddof=1)*(len(m[2])-1)/np.sqrt(len(m[2])))
        out[name]=dict(spectral=[m[0],se],spectral_vs_start=gain(m,stats(base[sl])),
                       spectral_vs_reference=gain(m,values['reference']),
                       reciprocal_vs_reference=gain(values['reciprocal'],values['reference']))
        print(key,name,'spectral %.2f±%.2f saves %.2f±%.2f reciprocal vs ref %.2f±%.2f'%(m[0],se,*out[name]['spectral_vs_start'],*out[name]['reciprocal_vs_reference']))
    return out
if __name__=='__main__':save('neural_split.json',{k:group(k) for k in ('cap','zero')})
