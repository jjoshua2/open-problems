"""Preserve within-model uncertainties for exploratory, equal-weight model averages."""
import numpy as np,json
from pathlib import Path
from itertools import product
p=Path('origins/data')
def read(tag):return json.loads((p/(tag+'.json')).read_text())
def pool(y):
    y=np.array(y);return [y[:,0].mean(),np.linalg.norm(y[:,1])/len(y)]
def diff(a,b):return [a[0]-b[0],np.hypot(a[1],b[1])]
def run():
    data=read('order')
    s=[v for tag,v in data.items() if tag.startswith('mix')]
    assert len(s)==8
    avg=dict(gap=pool([v['gap'] for v in s]))
    for name in ['site','all','outer']:
        avg[name]={k:pool([v[name][k] for v in s]) for k in ['hex','raw','spin']}
    loc=read('local')
    for n in [74,114]:
        v=[b for t,b in loc.items() if t.startswith('bare'+str(n))]
        avg[str(n)]={k:pool([a[k] for a in v]) for k in ['old','new','delta']}
    order=read('response');swap=read('swap')
    a=[''.join(t) for t in product('AB',repeat=3)]
    old=pool([order[t]['root'] for t in a if t[-1]=='A'])
    new=pool([order[t]['root'] for t in a if t[-1]=='B'])
    pred=-np.mean([swap['table'][t]['metric'][0] for t in a])
    control=read('confirm')
    amp={}
    for r in (30,90):
        t=read('fluid54_'+str(r))['traj']
        amp[r]=diff(t[0]['energy']['energy'],t[-1]['energy']['energy'])
    g=read('midpoint');amp[60]=diff(g['naive']['energy']['energy'],g['transferred']['energy']['energy'])
    n=54;L=(n*4*np.pi/3)**(1/3);Q=2*np.pi/L
    v=np.array(list(product([-1,0,1],repeat=3)))
    k2=((v[:,None]-v[None,:])**2).sum(-1)*Q**2
    hf=dict(t=(v*v).sum(-1).mean()*Q**2/2,selfTerm=-1.4186487397403098/L,exchange=-2*np.pi/L**3*(1/k2[k2>0]).sum()/27)
    res=dict(equalWeight=avg,old=old,new=new,projected=pred,amplitude=amp,hf=hf,
             firstDirect=diff(control['post90']['draw']['energy']['energy'],control['second90']['draw']['energy']['energy']))
    if (p/'restart.json').exists():
        q=read('restart')
        if 'post' in q:res['restartDirect']=diff(q['post']['draw']['energy']['energy'],q['second']['draw']['energy']['energy'])
    (p/'summary.json').write_text(json.dumps(res,indent=1))
    print(res)
if __name__=='__main__':run()
