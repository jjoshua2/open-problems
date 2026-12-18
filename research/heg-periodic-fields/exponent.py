"""Conditional delete-chain error for the effective cross-dimensional power.
The pilot and both prefactor and donor are fixed. Test-cell optimization is retrospective.
"""
from bridge import *
def profile(r):
    g=Gas(14,r)
    locked=json.load(open(f'results/bridge{r}.json'))
    c=np.array(locked['bridge'])/(.5*(r/30)**1.2)
    y=g.draw(seed=83000,count=2048)
    stats=[]
    for a in chunks(y):
        t=features(g,a[:,7:]).transpose(0,2,1)@c[:-1]
        stats.append(np.stack([t[:,0]+c[-1],(t[:,1:]**2).sum(1)*5e5/g.n/g.r**2],1))
    stats=np.vstack(stats).reshape(*y.shape[:2],2)
    def curve(p):
        a,b=energy(y,stats,.5*(r/30)**p)
        return np.r_[a.sum()/b.sum(),(a.sum()-a)/(b.sum()-b)]
    assert abs(curve(1.2)[0]-locked['energy'][2])<1e-6
    return curve

def optimum_profile(f,center):
    # Vectorized Newton updates of pooled and all omitted-chain objectives.
    p=np.full(33,center);h=.0005
    for _ in range(6):
        a,b,c=f(p-h),f(p),f(p+h)
        p-=.5*h*(c-a)/(a-2*b+c)
    return p

def summarize(a):
    return [float(a[0]),float(a[1:].std()*np.sqrt(len(a)-2))]

def evaluate():
    # Each function accepts a scalar exponent. Estimate pooled and omitted profiles
    # from a local fourth-order interpolation and cross-check the pooled optimum.
    fs={r:profile(r) for r in (40,70,90)}
    fs['mean']=lambda p:sum(fs[r](p) for r in (40,70,90))/3
    ans={}
    for r,f in fs.items():
        opt=minimize_scalar(lambda p:f(p)[0],bounds=(.6,1.7),method='bounded').x
        grid=opt+np.linspace(-.08,.08,11)
        poly=np.polynomial.polynomial.polyfit(grid-opt,np.stack([f(p) for p in grid]),4)
        p=optimum_profile(lambda x:np.polynomial.polynomial.polyval(x-opt,poly,tensor=False),opt)
        assert abs(p[0]-opt)<.0001
        ans[r]=dict(power=summarize(p),vs_linear=summarize(f(1)-f(1.2)),
                    vs_4_3=summarize(f(4/3)-f(1.2)),max_omit_shift=float(abs(p[1:]-p[0]).max()))
        print(r,ans[r],flush=True)
    json.dump(ans,open('results/exponent.json','w'),indent=1)
if __name__=='__main__':evaluate()
