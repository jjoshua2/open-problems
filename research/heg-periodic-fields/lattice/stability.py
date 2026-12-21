"""Sensitivity to freezing the same 37 radial shape and transferring by sqrt(rs)."""
from bf2 import *
from texture import run as measure
def probe(r,repeat=False,fresh=False):
    s=System(2,r,'fluid');init(s)
    p=np.array(json.load(open(dest/'bf64_37.json'))['steps'][-1]['params'])*np.sqrt(r/37)
    seed=(66000000 if fresh else 64000000)+1000*r
    y=s.draw(p,seed,32,3500,1152,6) if repeat else s.draw(p,seed,20,2700,800,6)
    name=('fresh' if fresh else 'rep' if repeat else '')+f'fixed64_{r}';np.save(cache/name,y)
    ans=dict(seed=seed,params=p.tolist(),stats=desc(y),peaks=s.peaks(y))
    print(name,ans,flush=True);(dest/(name+'.json')).write_text(json.dumps(ans,indent=1))
    measure(name)
if __name__=='__main__':
    for t in sys.argv[1:]:probe(int(t.removeprefix('rep').removeprefix('fresh')),not t.isdigit(),t.startswith('fresh'))
