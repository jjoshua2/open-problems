"""Extra checks on cases flagged by the split and kinetic diagnostics."""
from engine import *
def check(key,tag,r,seed):
    m=Trial(tag,32 if r==33 else r)
    p=np.array(result(key)['params'] if r==33 else result(key)[-1]['params'])
    m.r=m.s.r=r;m.K=5e5/64/r**2
    spec=(24,1024,4600,7)
    y=m.draw(p,seed,*spec);a=m.details(p,y,seed);a['spec']=spec
    dump('audit'+key,a)
    print(key,a['stats'],a.get('projection',{}).get('energy'),flush=True)
if __name__=='__main__':
    check('localC33','interpcrystal64_32',33,97203300)
    check('altdipbf64_30','dipbf64_30',30,97203000)
