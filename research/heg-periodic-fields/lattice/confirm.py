"""Fresh backflow liquid samples after the exploratory triangular texture sweep."""
from bf2 import *
from texture import run as measure
def repeat(r):
    seed=62000000+1000*r
    if r==27:
        s=System(2,r);p=np.array(json.load(open(dest/'lowercrystal64_27.json'))[-1]['params'])
        y=s.draw(p,seed,24,2800,832,6)
        out=dict(seed=seed,draw=desc(y),projection=proj(s,p,y,seed+100))
        print(out,flush=True);(dest/'repeat27.json').write_text(json.dumps(out,indent=1))
    s=System(2,r,'fluid');init(s)
    v=json.load(open(dest/(f'bf64_{r}.json' if r==34 else 'lowerfluid64_27.json')))
    p=np.array((v['steps'] if r==34 else v)[-1]['params'])
    y=s.draw(p,seed+200,24,3000,896,6);name=f'repbf64_{r}';np.save(cache/name,y)
    out=dict(seed=seed+200,stats=desc(y),peaks=s.peaks(y))
    print(out,flush=True);(dest/(name+'.json')).write_text(json.dumps(out,indent=1))
    measure(name)
    solve.fn=fn
if __name__=='__main__':
    for t in sys.argv[1:]:repeat(int(t))
