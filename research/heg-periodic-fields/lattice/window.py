"""Independent fixed-parameter interpolation between trained 75 and 90 models."""
from translate import *
from continue54 import dim,restore,sample,stats,repeats
def fluid(r):
    return np.asarray(json.load(open(dest/f'fluid{r}.json'))[-1]['params'])
def run(r,repeat=False):
    s=System(3,r)
    z=(np.sqrt(r)-np.sqrt(75))/(np.sqrt(90)-np.sqrt(75))
    p=restore((1-z)*dim(fluid(75),75)+z*dim(fluid(90),90),r) if 75<r<90 else fluid(r)
    seed=(58800000 if repeat else 54800000)+int(1000*r)
    y=sample(p,r,seed,True)
    a=dict(r=r,seed=seed,fluid=dict(params=p.tolist(),walk=stats(y),repeat=repeats(y),peaks=s.peaks(y)))
    print(r,'fluid',a['fluid']['walk'],flush=True)
    if 75<r<90:
        q=(1-z)*get(System(3,75))+z*get(System(3,90))
        x=s.draw(q,seed+100,20,2800,896,6)
        a['crystal']=dict(params=q.tolist(),draw=desc(x),peaks=s.peaks(x),projection=proj(s,q,x,seed+200))
        print(r,'crystal',a['crystal']['draw'],a['crystal']['projection'],flush=True)
    prefix='rerun' if repeat else 'window'
    (dest/f'{prefix}{r}.json').write_text(json.dumps(a,indent=1))
if __name__=='__main__':
    for item in sys.argv[1:]:
        tag=item.removeprefix('rep');run(float(tag) if '.' in tag else int(tag),item.startswith('rep'))
