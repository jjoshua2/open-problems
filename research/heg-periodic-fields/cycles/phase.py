"""Three-point susceptibility of energy to the phase displacement h."""
from iterate import *
def fit(item):
    g,v,c=start(item)
    z=np.load(cache/('init'+item+'.npz'))
    x=z['x'][:,::4].copy()
    e=z['e'].reshape(24,-1)[:,::4].flatten()
    G=z['G'].reshape(24,640,-1)[:,::4].reshape(len(e),-1)
    step=.005
    q=np.eye(23)[18]*step*(g.L/(2*np.pi))**2
    r,t=evals(g,x,e,G,v,[v-q,v+q],dress)
    res=report(x,e,r,t,['minus','plus'])
    b=vals(r,t,x.shape[:2]).sum(1)
    def solve(y,ref):
        a=y[...,1]/y[...,0]-ref[...,None]
        p,m=a[...,1],a[...,0]
        return .5*step*(m-p)/(p+m)
    E=e.reshape(24,-1).mean(1)
    p=solve(b.sum(0),E.mean())
    jk=solve(b.sum(0)-b,(E.sum()-E)/23)
    res['h0']=v[18]*(2*np.pi/g.L)**2
    res['delta']=[p,jk.std()*np.sqrt(23)]
    print(item,res,flush=True)
    (out/'data'/('phase'+item+'.json')).write_text(json.dumps(res,indent=1))
if __name__=='__main__':
    for item in sys.argv[1:]:fit(item)
