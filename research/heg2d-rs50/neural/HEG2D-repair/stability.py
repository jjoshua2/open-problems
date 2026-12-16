# SPDX-License-Identifier: Apache-2.0
"""Check whether one group, run segment or chain accounts for a paired gain."""
from report import np,save,terms,held,unpack,stats,evaluate,gain,rhat

def compare(k):
    r=np.load('archive/'+k+'.npz')
    y={name:evaluate(unpack(r['z'][:,:,1]),a) for name,a in terms(k).items()}
    a,b=y['reciprocal'],y['reference']
    u,v=stats(a),stats(b)
    z=v[1]-u[1]
    loo=v[2]-u[2]
    result=dict(influence_rhat=rhat(z),loo_range=[loo.min(),loo.max()],full=gain(u,v))
    for name,sl in [('first',np.s_[:,:40]),('last',np.s_[:,40:]),('even',np.s_[::2]),('odd',np.s_[1::2])]:
        result[name]=gain(stats(a[sl]),stats(b[sl]))
    return result
if __name__=='__main__':
    d={k:compare(k) for k in held}
    for k,r in d.items():
        print(k,'rhat %.3f loo %.2f..%.2f first %.2f±%.2f last %.2f±%.2f even %.2f±%.2f odd %.2f±%.2f'%(r['influence_rhat'],*r['loo_range'],*r['first'],*r['last'],*r['even'],*r['odd']))
    save('stability.json',d)
