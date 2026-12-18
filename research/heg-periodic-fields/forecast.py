"""Frozen residual transfer, holding the target's existing Slater-Jastrow-backflow fixed."""
import numpy as np
def source(n,r):
    return np.load(f'model/{n}_{r}.npy')
def forecast(n,r):
    if n==14:
        a,b=(30,60) if r<=40 else (60,80)
        t=(r-a)/(b-a)
        primary=(1-t)*source(n,a)+t*source(n,b)
        s=min([30,60,80],key=lambda x:abs(x-r))
    else:
        s=30 if n%2 else 20
        primary=source(n,s)*(r/s)
    return dict(primary=primary,**{name:source(n,s)*(r/s)**p for name,p in
               [('fixed',0),('sqrt',.5),('linear',1),('fourThirds',4/3),('threeHalves',1.5),('quadratic',2)]})
train=['14_30','14_60','14_80','26_20','42_20','21_30','37_30']
test=['14_40','14_70','14_90','26_10','26_30','42_30','21_20','21_40','37_20']
