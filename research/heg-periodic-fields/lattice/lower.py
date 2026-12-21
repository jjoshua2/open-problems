"""Short transfer downward in rs on the matched triangular cell, with two joint amplitude/width steps."""
from translate import *
from bf2 import init
import solve
def run(r,kind):
    s=System(2,r,kind);seed=59700000+r*1000+(100000 if kind=='fluid' else 0)
    if kind=='fluid':
        init(s);p=np.array(json.load(open(dest/'bf64_30.json'))['steps'][-1]['params'])
    else:
        solve.fn=fn;p=get(System(2,30))
    p*=np.sqrt(r/30)
    rows=[]
    for j in range(3):
        y=s.draw(p,seed+100*j,12,1100,320,4) if j<2 else s.draw(p,seed+100*j,20,2800,800,6)
        a=dict(seed=seed+100*j,params=p.tolist(),stats=desc(y),peaks=s.peaks(y));rows.append(a)
        if j<2:p,a['solve']=s.update(p,y,.62)
        else:
            if kind=='crystal':a['projection']=proj(s,p,y,seed+300)
            np.save(cache/(s.tag if kind=='crystal' else f'bf64_{r}'),y)
        print(r,kind,j,a['stats']['E'],a.get('projection'),flush=True)
    (dest/('lower'+s.tag+'.json')).write_text(json.dumps(rows,indent=1))
if __name__=='__main__':
    for item in sys.argv[1:]:
        for k in ('crystal','fluid'):run(int(item),k)
