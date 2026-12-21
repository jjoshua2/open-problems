"""Impact of changing amplitude on the exterior-conditioned local contrast."""
from exterior import *
from solve import gate
import sys
sys.path.insert(0,'order')
import spatial,paired
spatial.root=paired.root=dest
def run(tag):
    y=np.load(cache/(tag+'.npy'));x=y[:,:,7:].reshape(-1,148);h=y.shape[:2]
    data=json.load(open(dest/'direct74.json'))
    D=np.vstack([np.column_stack([feat(t,2,w)[:,:,0] for w in [old,narrow(2)]]) for t in np.array_split(x,96)])-data['mu']
    oldp=json.load(open('order/data/compact.json'))
    np.testing.assert_allclose(data['mu'][:2],oldp['mu'])
    W0,_=gate(D[:,:2]@oldp['weight'],'poly')
    weights=dict(compact=W0)
    for key in ('oldboth','geom','all','twoSpin','fourSpin','spectator','pairOnly','dipoles','quadrupoles','pairDipole','signedQuad'):
        p=data['model'][key];v=D[:,p['ids']]@p['coef']
        weights[key]=gate(v,'fifth')[0]
    mat=np.vstack([probabilities(t.reshape(-1,74,2))[0] for t in np.array_split(x,160)])
    def res(w):
        a=(mat*w[:,None,None]).reshape(*h,2,9).sum(1)
        b=np.concatenate([a.sum(0)[None],a.sum(0)[None]-a])
        obs=b[:,:,1]/b[:,:,0];ex=b[:,:,2]/b[:,:,0];delta=obs-ex
        return np.array([obs@[-1,1],ex@[-1,1],delta@[-1,1]])
    def pack0(v):return dict(zip(['observed','exchange','residual'],map(jk,v)))
    ref=weights['all' if tag=='star74' else 'compact']
    vals={k:res(t/ref) for k,t in weights.items()}
    out={k:pack0(v) for k,v in vals.items()}
    for a,b in [('all','compact'),('geom','compact'),('all','geom'),('oldboth','compact')]:
        out[a+'Minus'+b]=pack0(vals[a]-vals[b])
    for name in ['twoSpin','fourSpin','spectator','pairOnly','dipoles','quadrupoles','pairDipole','signedQuad']:
        out[name+'Minusgeom']=pack0(vals[name]-vals['geom'])
    (dest/('change'+tag+'.json')).write_text(json.dumps(out,indent=1))
    print(tag,out['allMinuscompact'],out['allMinusgeom'],flush=True)
if __name__=='__main__':
    spatial.run('star74')
    paired.run('star74')
    for t in ('compact74','star74'):run(t)
