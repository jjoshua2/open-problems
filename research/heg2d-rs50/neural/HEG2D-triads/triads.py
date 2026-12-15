# SPDX-License-Identifier: Apache-2.0
"""D4-orbit averages of real spin-spin-charge and charge-charge-charge spectra."""
from itertools import product,combinations_with_replacement
import numpy as np
from reference import *
from concurrent.futures import ProcessPoolExecutor
spin=np.repeat([1.,-1.],13)
def make_terms(limit=32):
    points=[(i,j) for i,j in product(range(-6,7),repeat=2) if 0<i*i+j*j<=limit]
    waves={}; groups={}
    def orbit(term):
        items=set()
        for a,b,c in product((-1,1),(-1,1),(0,1)):
            items.add(tuple(sorted((s,a*v[c],b*v[1-c]) for s,*v in term)))
        rep=min(items)
        if rep not in groups:
            groups[rep]=[tuple(waves.setdefault(i,len(waves)) for i in r) for r in sorted(items) if r<=tuple(sorted((s,-x,-y) for s,x,y in r))]
    for i,j in points:
        for s in (0,1):
            orbit([(s,i,j),(s,-i,-j)])
    for (i,j),(k,l) in combinations_with_replacement(points,2):
        if (i+k,j+l) not in points: continue
        for s in (0,1):
            orbit([(s,i,j),(s,k,l),(0,-i-k,-j-l)])
    return np.array(list(waves)),groups
waves,groups=make_terms()
keys=list(groups)
def select(idx):
    rows=[groups[keys[i]] for i in idx]
    sizes=np.array(list(map(len,rows)))
    data=np.array([list(row)+[-1]*(3-len(row)) for group in rows for row in group])
    active,r=np.unique(data[data>=0],return_inverse=True)
    data[data>=0]=r
    w=waves[active]
    K=2*np.pi*w[:,1:]
    signs=np.where(w[:,0,None],spin,1.)/np.sqrt(N)
    return K,signs,data.T,np.cumsum(sizes)-sizes,sizes
def fields(y,z,mode,full=False):
    K,signs,(a,b,c),starts,sizes=mode
    phase=np.exp(1j*(K@y.transpose(0,2,1)))*signs
    rho=np.column_stack([phase.sum(-1),np.ones(len(y))])
    u,v,w=[rho[:,i] for i in [a,b,c]]
    def agg(r):
        return np.add.reduceat(r.real,starts,axis=1)/sizes
    f=agg(u*v*w)
    if not full:
        dr=(phase*(K@z.reshape(-1,N,2).transpose(0,2,1))).sum(-1)*1j
        d=np.column_stack([dr,np.zeros(len(y))])
        return f,agg(d[:,a]*v*w+d[:,b]*u*w+d[:,c]*u*v)
    grad=np.zeros((len(y),52,len(starts)))
    # Chain rule via mode derivatives. The extra constant column handles powers.
    mat=np.zeros((len(starts),len(y),len(K)+1),complex)
    ii=np.repeat(np.arange(len(starts)),sizes)
    for col,t in zip((a,b,c),(v*w,u*w,u*v)):
        np.add.at(mat.transpose(0,2,1),(ii,col),t.T)
    mat=mat.transpose(1,0,2)[:,:,:-1]/sizes[:,None]
    for j in range(2):
        grad[:,j::2]=-(mat@(phase*K[:,j,None])).imag.transpose(0,2,1)
    return f,grad
def info(seed):
    z=np.load(f'cache/{seed}.npz')
    x=np.load(OUT/f'samples_{seed}.npz')['positions'].reshape(-1,N,2)
    return x,z['energy'],z['log'],z['z']
def screen(seed):
    y,e,l,z=info(seed)
    mode=select(range(len(keys)))
    w=np.exp(l);w/=w.mean()
    e=e-np.mean(e*w)
    f,d=map(np.vstack,zip(*(fields(y[i:i+96],z[i:i+96],mode) for i in range(0,len(e),96))))
    f-=w@f/len(w)
    force=(w[:,None]*(f*e[:,None]+(1e6/DEN)*d)).reshape(24,400,-1).mean(1)
    var=w@(f*f)/len(w)
    np.savez(f'cache/s{seed}.npz',force=force,var=var)
def label(k):
    return ''.join('s' if i[0] else 'c' for i in k)+'-'+'-'.join(str(x*x+y*y) for s,x,y in k)
def report(seeds):
    zs=[np.load(f'cache/s{s}.npz') for s in seeds]
    f=np.vstack([z['force'] for z in zs])
    var=np.mean([z['var'] for z in zs],axis=0)
    a=f.mean(0)/np.sqrt(var)
    b=f.std(0,ddof=1)/np.sqrt(var*len(f))
    return a,b,var
if __name__=='__main__':
    if 'run' in sys.argv:
        with ProcessPoolExecutor(5) as pool:
            list(pool.map(screen,train))
    a,b,var=report(train)
    print(len(keys))
    for s in ['cc','ss','ccc','css']:
        idx=[i for i in range(len(keys)) if label(keys[i]).split('-')[0]==s]
        for i in sorted(idx,key=lambda k:-abs(a[k]/b[k]))[:12]:
            print(i,label(keys[i]),round(a[i],3),round(b[i],3),round(a[i]/b[i],2),keys[i])
