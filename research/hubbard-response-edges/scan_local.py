"""Profile the bounded step radius by a ratio of quadratics. Training data only."""
import numpy as np
from joint import kernel,STATES,data,local,contrast
from analyze import save

def profile(k,ly,taus=(.375,.75,1.5,3.,6.,12.,24.)):
    base=local(k,ly,0.)
    out=[]
    steps=np.arange(1,400)*.002
    for tau in taus:
        p=local(k,ly,1.,tau); m=local(k,ly,-1.,tau)
        lin=(p-m)*.5
        quad=(p+m)*.5-base
        z=np.array([base,lin,quad]).sum((1,2))
        a,b,c,d=(z[0]+steps[:,None]*z[1]+(steps[:,None]**2)*z[2]).T
        for policy,fraction in [('signed',0),('half',.5),('abs',1)]:
            obj=(a+fraction*(c-d))/b
            idx=obj.argmin()
            e=steps[idx]
            r=base+e*lin+e**2*quad
            v,se,_=contrast((-1,base),(1,r))
            out.append(dict(ly=ly,tau=tau,curvature=policy,alpha=e,train_delta=v,train_se=se,
                       train_upper=(a[idx]+c[idx]-d[idx])/b[idx]-z[0,0]/z[0,1]))
    return out
if __name__=='__main__':
    tab=[]
    for ly,label,seed in [(16,'eight',701),(32,'one',701)]:
        k=kernel(*data(ly,seed),ly,STATES[label])
        tab.extend(profile(k,ly))
    for r in tab:print(r['ly'],r['tau'],r['curvature'],round(r['alpha'],3),*[round(r[k]*1e6) for k in ['train_delta','train_se','train_upper']])
    save('radii.csv',tab)
