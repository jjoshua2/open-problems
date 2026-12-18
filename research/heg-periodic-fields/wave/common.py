from pathlib import Path
import sys
sys.path.insert(0,'return')
from direct3 import donor3,coeff,draw,Gas,Large,paths,np,json,rhat,root,ct,packed,forecast,source,modes
from evaluator import params_for
from shells import features2
from validate import assess,contrast
import time
out=Path('wave/data')
cache=Path('../banks')
def init(item):
    n,r=map(int,item.split('_'))
    if n==14:
        g=Gas(n,r)
        return g,donor3(r,6),6,coeff(g)
    g=Large(n,r)
    return g,params_for(n,r,'joint')['coeff'],2,None
def save(key,s):
    (out/(key+'.json')).write_text(json.dumps(s,indent=1,allow_nan=False)+'\n')
def se(x):
    a=x.mean(1)
    return [a.mean(),a.std(ddof=1)/np.sqrt(len(a))]
def sample(item):
    g,c,o,s=init(item)
    start=time.time()
    y=draw(g,c,o,seed=331000,burn=1000,thin=4,count=1024 if g.n==14 else 512,chains=32 if g.n==14 else 24,spec=s)
    np.save(cache/f'wave{item}',y)
    print(item,time.time()-start,se(y[:,:,5]),rhat(y[:,:,0]),flush=True)
if __name__=='__main__':
    for item in sys.argv[1:]:sample(item)
