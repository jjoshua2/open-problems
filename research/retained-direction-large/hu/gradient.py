"""Explore correlation of residuals with diagonal spin and charge observables."""
import numpy as np
import json
from pathlib import Path
def features(x,resp):
    x=x.reshape(-1,8,8)
    q=(x&1)+(x>>1)-1
    s=(x==1).astype(int)-(x==2)
    r,c=np.indices((8,8))
    m=s*(-1)**(r+c)
    d=(q==1).astype(int)
    h=(q==-1).astype(int)
    def total(y):return y.sum((1,2))
    def nn(y):return sum(np.roll(y,v,(1,2)) for v in [(0,1),(0,-1),(1,0),(-1,0)])
    def n2(y):return sum(np.roll(y,v,(1,2)) for v in [(1,1),(1,-1),(-1,1),(-1,-1)])
    def n3(y):return sum(np.roll(y,v,(1,2)) for v in [(0,2),(0,-2),(2,0),(-2,0)])
    f={'D':total(d),'M':total(m),'M2':total(m)**2,'qstag2':total(q*(-1)**(r+c))**2}
    for a,b,k in [(d,h,'dh'),(h,h,'hh'),(d,d,'dd'),(m,m,'mm'),(q,q,'qq'),(m,h,'mh'),(m,d,'md')]:
        for z,n in enumerate([nn,n2,n3],1): f[k+str(z)]=total(a*n(b))
    for a,k in [(d,'d'),(h,'h'),(m,'m')]:
        for b,l in [(d,'d'),(h,'h'),(m,'m')]:
            f[k+'-'+l+'2']=total(a*nn(b)**2)
    f['freeD']=total(d*(nn(h)==0))
    f['freeH']=total(h*(nn(d)==0))
    f['pair']=total(d*(nn(h)==1))
    f['plaquette']=total(m*np.roll(m,1,1)*np.roll(m,1,2)*np.roll(m,(1,1),(1,2)))
    f['aroundH']=total(h*(np.roll(m,1,1)*np.roll(m,-1,1)+np.roll(m,1,2)*np.roll(m,-1,2)))
    f['sat']=np.arctan(resp)
    f['sat2']=np.arctan(resp-1)**2
    f['sign']=np.sign(resp)
    return f
def check(u):
    result={}
    for seed in [15901,15902]:
        a=np.load(f'{u}-{seed}.npz')
        f=features(a['x'],a['factor'])
        for k,v in f.items():
            w=(v-v.mean())/(1.e-12+v.std())*(a['el']-a['el'].mean())
            g=w.reshape(16,-1).mean(1)
            result.setdefault(k,[]).append([float(g.mean()),float(g.std(ddof=1)/4)])
    order=sorted(result,key=lambda k:-abs(sum(o[0] for o in result[k]))/np.hypot(*[o[1]+1e-12 for o in result[k]]))
    for k in order[:9]:
        print(u,k,np.round(result[k],4).ravel(),np.round(sum(o[0] for o in result[k])/np.hypot(*[o[1]+1e-12 for o in result[k]]),2))
    Path(f'grad-{u}.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    check(8)
    check(4)
