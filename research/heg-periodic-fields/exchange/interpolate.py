"""No training inside the 30..37 window. Same interpolation for both competitors."""
from directrun import *
def model(r,crystal):
    prefix='crystal64_' if crystal else 'bf64_'
    def coeff(a):
        tag=prefix+str(a)
        p=np.array(json.load(open(dest/(tag+'.json')))['steps'][-1]['params'])
        return np.r_[p,compact(tag)]
    x=(np.sqrt(r)-np.sqrt(30))/(np.sqrt(37)-np.sqrt(30))
    p=(1-x)*coeff(30)+x*coeff(37)
    s=System(2,r,'crystal' if crystal else 'fluid')
    if not crystal:init(s)
    s.size=len(p)
    obj=ct.CDLL('./exchange/'+('sites' if crystal else 'twist')+'.so')
    solve.fn=obj.fermion;solve.fn.argtypes=fn.argtypes;solve.fn.restype=None
    return s,p
def run_interp(r,repeat):
    ans={}
    for c in [True,False]:
        s,p=model(r,c);seed=(81200000 if repeat else 80200000)+r*1000+100*int(c)
        z='interp'+('rep' if repeat else '')+s.tag
        y=s.draw(p,seed,20,2800,896,6);v=dict(stats=desc(y),peaks=s.peaks(y),seed=seed,params=p.tolist())
        if c:v['projection']=proj(s,p,y,seed+50)
        np.save(cache/z,y);ans[s.kind]=v
        print(z,v['stats']['E'],v['stats']['groups'],v['stats']['time'],flush=True)
    u,e=ans['crystal']['projection']['energy'];v,h=ans['fluid']['stats']['E']
    ans['gap']=[u-v,np.hypot(e,h)]
    print(r,ans['gap'],flush=True)
    dump('interp'+('rep' if repeat else '')+str(r),ans)
if __name__=='__main__':
    for t in sys.argv[1:]:run_interp(int(t.removeprefix('rep')),t.startswith('rep'))
