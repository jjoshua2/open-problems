# SPDX-License-Identifier: Apache-2.0
"""Exact symmetric finite-product split at fixed d, differenced over d."""
from data import *
from geometry import row

def terms(R,z=None,a=spectral):
    # At each d, E_hi-E_lo = mean(w_bar * delta_e + delta_w * e_bar)
    w0,w1=[weights(evaluate(R,b*a)[:,:,0]) for b in [.5,1.]]
    w=.5*(w0+w1)
    dw=w1-w0
    l,e,F,M,K=R
    m=M@a
    q=(K@a)@a
    out=dict(linear=.5*(w*m).sum(),quadratic=.75*(w*q).sum(),
             tilt_MK=(dw*(.75*m+.625*q)).sum())
    if z is None:
        out['tilt_intercept']=(dw*e).sum()
    else:
        for j,key in enumerate(['base','potential','metric','divergence'],1):
            out[key]=(dw*z[:,:,j]).sum()
    return out


def dissect(rows,z=None):
    l,h=[terms(v,None if z is None else z[:,:,i]) for i,v in enumerate(rows)]
    d={k:l[k]-h[k] for k in l}
    i=contrasts(list(map(stats,corners(rows))))['interaction'][0]
    np.testing.assert_allclose(sum(d.values()),i,atol=1e-7)
    # Common log-Jacobian counterfactual to separate its role in the weights.
    common=.5*(rows[0][0]+rows[1][0])
    f,g=[terms((common,*v[1:])) for v in rows]
    d['common_j']=sum(f.values())-sum(g.values())
    d['weight_j']=i-d['common_j']
    d['I']=i
    return d


def compare(k,folder='draws'):
    base,rs,z=fresh(k,folder)
    rows=rs[2:]
    mat=z[:,:,2:]
    d=dissect(rows,mat)
    loo=[dissect([select(y,np.arange(len(z))!=j) for y in rows],np.delete(mat,j,axis=0))
         for j in range(len(z))]
    err={a:(len(loo)-1)*se(np.array([y[a] for y in loo])) for a in d}
    ext=[row(mat[:,:,i]) for i in range(2)]
    result={}
    for key,a in dict(spectral=np.r_[spectral,0,0],pair=np.array([5/3,0,0,0,0,0]),
                      motion=np.r_[0,spectral[1:],0,0],fixed_core=np.r_[0,spectral[1:],5/3,0],
                      reciprocal=np.r_[reciprocal(dims(k)[1]),0,0]).items():
        ys=corners(ext,a=a)
        result[key]=contrasts(list(map(stats,ys)))
        result[key]['vs_spec']=gain(stats(ys[-1]),stats(corners(rows)[-1]))
    result['midpoint']=gain(stats(evaluate(ext[-1],np.eye(6)[-1])),stats(corners(rows)[-1]))
    if k in (targets[0],targets[-1]):
        u=fresh(k,folder,16)[1][2:]
        result['subdivision']=gain(stats(corners(u)[-1]),stats(corners(rows)[-1]))
    return dict(terms=d,jack_se=err,ablation=result)


if __name__=='__main__':
    d={k:dissect(archived(k)[1]) for k in old[0]}
    for k,v in d.items():
        print(k,np.round(list(v.values()),2))
    save('decomposition.json',d)
    a={k:compare(k) for k in targets}
    for k,v in a.items():
        print(k,[(j,round(y,2),round(v['jack_se'][j],2)) for j,y in v['terms'].items()])
        print([(j,np.round(y['interaction'] if type(y)==dict else y,2).tolist()) for j,y in v['ablation'].items()])
    save('mechanism.json',a)
