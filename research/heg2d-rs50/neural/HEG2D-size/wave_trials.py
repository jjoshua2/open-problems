# SPDX-License-Identifier: Apache-2.0
"""Shape and width development on stored energies."""
from inspect_shape import *
def models(k):
    n,r,u,L=box(k)
    return dict(third=[1,1/3,0,0],two=[1,0,.25,0],spin=[1,0,.25,-1/48 if u<n else 0],thin=[0,0,.25,0],
                stiff=[1,0,.5,-.05],slope=[1,0,.25*30/r,0],flat=[1,0,.2,0],strong=[1,0,.333,0],
                broad=[2,0,.25,0],free=[1,1/3,.125,0])
def arms(name):
    a=mb.read(name)
    k,b,_,_=pj.vectors(name)
    return {j:mb.evaluate(a,b+np.insert(t,2,0)) for j,t in models(k).items()}
if __name__=='__main__':
    print(list(models('29_P_29_0_30')))
    for name in names:
        d=arms(name)
        g=[contrast([d['third'],z],[1,-1]) for z in list(d.values())[1:]]
        print(name,np.round(np.array(g)[:,0],1),'err',round(g[0][1],2),'ess',round(stats(d['two'])[3],2))
