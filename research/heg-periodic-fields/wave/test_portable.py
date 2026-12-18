"""NumPy reference vs new pair-contracted value path and analytic gradient."""
from cells import *
from check import Fast
from evaluator import make
def test(item):
    g=target(item)
    d=json.load(open(out/f'size_{item}.json'))
    v=make(g.n,g.r)
    x=np.load(cache/f'new{item}_421000.npy')[:4,0,7:].copy()
    x[1]=x[0]+np.tile([.5,-.84],g.n)
    x[2]=x[0];x[2,1]+=g.L
    x[3]=x[0];x[3,:4]=x[0,[2,3,0,1]]
    errors=[]
    for name,L in d['coeff'].items():
        c=np.array(L)
        p=dict(base=np.array(d['base']),coeff=c)
        assert np.array_equal(g.p,p['base'])
        z=draw(g,c,2,x=x)
        vals=np.array([v(p,g.r*q) for q in x])
        assert (vals[:,0]==z[:,1]).all() and vals[0,0]==-vals[3,0]
        errors.extend([abs(vals[:,1]-z[:,0]).max(),np.ptp(vals[:,1]),abs(Fast(g,c,2,None)(x)-vals[:,1]).max()])
        direction=np.random.default_rng(901).normal(size=g.n*2)
        direction/=np.linalg.norm(direction)
        def f(h):return v(p,g.r*(x[0]+direction*h))[1]
        h=.0002
        errors.append(abs((8*(f(h)-f(-h))-f(2*h)+f(-2*h))/(12*h)-z[0,6:]@direction))
    assert max(errors)<1e-6
    return dict(max_log=max(errors[0::4]),invariance=max(errors[1::4]),fast=max(errors[2::4]),directional=max(errors[3::4]))
if __name__=='__main__':
    save('portable',{item:test(item) for item in donors})
