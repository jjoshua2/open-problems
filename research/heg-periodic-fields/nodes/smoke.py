"""Verify the exported artifacts and bracket old zeros in configuration space."""
from export import portable as moving
from stable import *
from hashlib import sha256
def check(path):
    item=path.stem.split('-')[-1]
    g=Gas(*map(int,item.split('_')))
    key=('response' if path.stem.startswith('response') else 'export')+item
    assert sha256(path.read_bytes()).hexdigest()==json.load(open(dest/f'{key}.json'))['sha256']
    p=dict(np.load(path));v=p['node']
    np.testing.assert_array_equal(g.p,p['base'])
    f=moving.make(dict(model=f'HEG{g.d}D',lattice='sc' if g.d==3 else 'square',params=dict(N_up=g.u,N_dn=g.u,rs=g.r)))
    rng=np.random.default_rng(79621)
    x=rng.uniform(-g.L/2,g.L/2,(40,g.n*g.d))
    old=det(g,x,zero)[:,0]
    l=x[0];r=x[np.flatnonzero(old[:,1]!=old[0,1])[0]]
    for j in range(46):
        q=(l+r)/2
        if det(g,q,zero)[0,0,1]==old[0,1]:l=q
        else:r=q
    w=det(g,[l,r],[zero,v])
    assert w[0,0,1]!=w[1,0,1] and w[0,1,1]==w[1,1,1]
    delta=min(w[:,1,0]-w[:,0,0])
    assert delta>12
    x[:2]=l,r
    pred=np.asarray([f(p,g.r*t) for t in x])
    z=direct(g,x,v,field=p['field'])
    assert np.all(det(g,x,v)[:,0,1]==pred[:,0])
    err=max(abs(pred[:,1]-z[:,2]).max(),abs(pred[:,1]-Model(g,v,p['field'])(x)).max())
    err=max(err,abs(pred[:,1]-Model(g,v,p['field'],fused=True)(x)).max())
    assert err<1e-6,err
    print(key,round(delta,2),err,flush=True)
    return dict(log_ratio_min=delta,width=float(np.linalg.norm(l-r)),err=err)
if __name__=='__main__':
    files=sorted(dest.parent.glob('*.npz'))
    assert len(files)==11
    result={path.name:check(path) for path in files}
    if '--save' in sys.argv:store('witness',result)
