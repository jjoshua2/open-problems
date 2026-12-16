# SPDX-License-Identifier: Apache-2.0
"""Exploratory residual projection at fixed neural nodes."""
from refine_neural import *
from refine_dev import score,step
def generate():
    raw=load()['rows'].reshape(-1,106)
    def part(x):
        y,u=positions(x,N)
        f,g=basis(y,k)
        z=rt.fw.batch(k,x)[:,4]
        R=calc(y,u,g)[-1]
        lin=2*s*(np.einsum('ni,nij->nj',R[:,:,0],R[:,:,1:])-np.einsum('ni,nij->nj',u,g))
        return z,f,lin,s*(R[:,:,1:].transpose(0,2,1)@R[:,:,1:])
    a=[np.vstack(v) for v in zip(*[part(raw[i:i+32]) for i in range(0,len(raw),32)])]
    a[0]=a[0].reshape(24,80,2)
    np.savez('.refine-cache/neural.npz',**dict(zip('zalh',a)))
def split(t,mask):
    return [t[0][mask]]+[a.reshape(24,80,*a.shape[1:])[mask].reshape(-1,*a.shape[1:]) for a in t[1:]]
def sweep(t):
    a,b=[split(t,(np.arange(24)//2)%2==j) for j in [0,1]]
    d,h=response(*t)
    p,q=response(*a)
    y,z=response(*b)
    for i,n in enumerate(labels):
        print(n,*np.round([p[i]/(2*np.sqrt(q[i,i])),y[i]/(2*np.sqrt(z[i,i])),d[i]/(2*np.sqrt(h[i,i])),-d[i]/(2*h[i,i])],4))
    result={}
    for key,ix in dict(pair=slice(6),spin=slice(6,12),local=slice(12,24),charge=slice(24,None),pairs=slice(12),all=slice(None)).items():
        result[key]={}
        for reg in [.001,.1,1.]:
            v=step(d,h,ix,reg)
            est=-d@v-v@h@v
            fit=score(t,v)
            ab=score(b,step(p,q,ix,reg))
            ba=score(a,step(y,z,ix,reg))
            print(key,reg,round(est,2),fit,ab,ba)
            result[key][str(reg)]=dict(v=v,est=est,fit=fit,ab=ab,ba=ba)
    return dict(terms=labels,d=d,h=h,scan=result)
if __name__=='__main__':
    generate()
    save(root/'neural_search.json',sweep(rt.dev.load('neural')))
