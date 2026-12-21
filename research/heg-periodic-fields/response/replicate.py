"""Frozen endpoint repeats, including an independent 32 check of connected spin axes."""
from engine import *
def run(tag,r,seed):
    m=Trial(tag,r)
    p=np.asarray(result('alt'+tag)[-1]['params'])
    spec=(24,1024,4200,7)
    y=m.draw(p,seed,*spec)
    z=m.details(p,y,seed);z['spec']=spec
    print(tag,z['stats'],flush=True)
    np.save(cache/('repeat'+tag),y);dump('repeat'+tag,z)
if __name__=='__main__':
    for item in sys.argv[1:]:
        k,r,s=item.split(':');run(k,int(r),int(s))
