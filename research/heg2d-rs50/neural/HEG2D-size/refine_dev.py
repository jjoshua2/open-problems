# SPDX-License-Identifier: Apache-2.0
from refine_model import *
from audit import diag
from projected import describe,valid
from pathlib import Path
from sys import argv
import spin_run, wave_forecast
cases={'train':'26','repeat':'26new','equal':'testSpin_equal','middle':'testSpin_middle','high':'testSpin_high','control':'test50b','polar':'test45p'}
def build(name):
    spin_run.activate()
    tag=cases[name]
    path,k=mb.cases[tag]
    z=mb.evaluate(mb.read(tag),profile(k))
    return [z,*source(path,k)]
def bank(name):
    t=build(name)
    np.savez(Path('.refine-cache',name+'.npz'),**dict(zip('zalh',t)))
def load(name):
    return list(np.load('.refine-cache/'+name+'.npz').values())
def step(d,h,ix,reg):
    b=np.zeros(len(d))
    b[ix]=-.5*np.linalg.solve((h+reg*np.diag(h.diagonal()))[ix,:][:,ix],d[ix])
    return b
def score(t,b):
    z=cost(*t,b)
    g=diag([t[0],z],{0:1,1:-1})
    return np.round([*g['value'],stats(z)[3],int(valid(g) and describe(z)['ok'])],2)
def dev(names):
    t=[load(n) for n in names]
    s=[response(*a) for a in t[:2]]
    d,h=[np.mean(a,axis=0) for a in zip(*s)]
    print('term  signed relief in sqrt microHa/e, train, repeat, pooled coefficient')
    for i,n in enumerate(labels):
        print(n,*np.round([x[i]/(2*np.sqrt(y[i,i])) for x,y in s]+[-d[i]/(2*h[i,i])],4))
    for key,ix in dict(pair=slice(6),spin=slice(6,12),local=slice(12,24),charge=slice(24,None),pairs=slice(12),all=slice(None)).items():
        for reg in [.001,.1,1.]:
            b=step(d,h,ix,reg)
            print(key,reg,round(-d@b-b@h@b,2),*[score(a,b) for a in t])
if __name__=='__main__':
    if argv[1]=='build':
        for n in argv[2:]:
            bank(n)
            print(n,flush=True)
    else:dev(argv[1:])
