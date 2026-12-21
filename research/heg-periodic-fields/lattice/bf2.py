"""Transfer square 74 backflow to the twisted triangular cell, refit only the pair amplitude."""
from translate import *
import solve
bf=ct.CDLL('./lattice/backflow.so')
bf.fermion.argtypes=fn.argtypes;bf.fermion.restype=None
def init(s):
    assert s.d==2 and s.kind=='fluid' and s.n==64
    v=np.array(json.load(open('return/weights.json'))['74_20']['base'])
    s.site=np.r_[s.site.ravel(),v[-1]/20,v[16:32]*20.**np.tile(np.arange(3,11),2)]
    solve.fn=bf.fermion
def run(r):
    s=System(2,r,'fluid');p=get(s);init(s)
    x=np.load(cache/(s.tag+'.npy'),mmap_mode='r')[0,0,7:]
    ref=s.evaluate(p,x)[0][0]
    def fd(h):
        dx=np.eye(s.h)*h
        a=s.evaluate(p,x+dx)[0][:,0];b=s.evaluate(p,x-dx)[0][:,0]
        return np.r_[(a-b)/(2*h)-ref[3:],(a+b-2*ref[0]).sum()/h**2-ref[1]]
    w=(4*fd(.00045)-fd(.0009))/3
    v=dict(grad=max(abs(w[:-1])),lap=w[-1],energy=abs(w[-1])*5e5/(s.n*r*r),steps=[])
    print(r,v,flush=True);assert v['energy']<.05 and v['grad']<1e-4
    for j in range(6):
        seed=56000000+r*1000+100*j
        y=s.draw(p,seed,12,840,240,4) if j<5 else s.draw(p,seed,20,2400,768,6)
        a=dict(seed=seed,params=p.tolist(),stats=desc(y),peaks=s.peaks(y));v['steps'].append(a)
        if j<5:p,a['solve']=s.update(p,y,.7 if j<3 else .5)
        else:np.save(cache/f'bf64_{r}',y)
        print(r,j,a['stats']['E'],a['stats']['std'],a['stats']['acceptance'],flush=True)
        (dest/f'bf64_{r}.json').write_text(json.dumps(v,indent=1))
if __name__=='__main__':
    for t in sys.argv[1:]:run(int(t))
