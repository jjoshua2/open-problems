# SPDX-License-Identifier: Apache-2.0
from triads import *
from pathlib import Path
dest=Path('states')
dest.mkdir(exist_ok=True)
src=(ROOT/'state.py').read_text()
assert src.count("return evaluate(params,jax.vmap(inverse)(x))")==1
src=src.replace('return evaluate(params,jax.vmap(inverse)(x))','''y = jax.vmap(inverse)(x)
        sign, value = evaluate(params,y)
        return sign,value+jax.vmap(lambda r: log_extra(params,r.reshape(26,2)/length))(y)''')
src+='''

# Density modes are normalized by sqrt(N). The last slot represents 1 for pairs.
def log_extra(p,y):
    n = p["triad"].shape[0]
    k,s,ix,index,scale = TABLES[n]
    phase = (2*j.pi)*(y@j.asarray(k).T)
    factor = j.asarray(s) / j.sqrt(26.)
    re = j.append(j.sum(factor*j.cos(phase),axis=0),1.)
    im = j.append(j.sum(factor*j.sin(phase),axis=0),0.)
    a,b,c = j.asarray(ix)
    terms = (re[a]*re[b]-im[a]*im[b])*re[c]-(re[a]*im[b]+im[a]*re[b])*im[c]
    return j.dot(terms,p["triad"][j.asarray(index)]*j.asarray(scale))

TABLES = {}
'''
info={}
for tag,d in dict(np.load('models.npz')).items():
    idx=np.flatnonzero(d)
    K,S,abc,jj,sizes=select(idx)
    active=np.unique([i for j in idx for row in groups[keys[j]] for i in row])
    table=[waves[active,1:].tolist(),np.rint(S.T*np.sqrt(26)).astype(int).tolist(),abc.tolist(),np.repeat(np.arange(len(idx)),sizes).tolist(),np.repeat(1./sizes,sizes).tolist()]
    src+=f'TABLES[{len(idx)}] = {repr(tuple(table))}\n'
    for b in [310052,685120]:
        org=ROOT/f'joint_{b}.npz'
        assert digest(org)==json.loads((ROOT/'checkpoints.json').read_text())[org.name]['sha256']
        p=dict(np.load(org));p['triad']=d[idx]
        name=f'{tag}_{b}.npz'
        np.savez(dest/name,**p)
        info[name]=dict(sha256=digest(dest/name),coefficients=len(idx),source=digest(org))
(dest/'state.py').write_text(src)
(dest/'checksums.json').write_text(json.dumps(info,indent=2))
