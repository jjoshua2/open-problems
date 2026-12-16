# SPDX-License-Identifier: Apache-2.0
"""Descriptive small-sample resolution, dropping reused source chains together."""
from residual_audit import *
def contrast(a):
    def E(z):
        x=z.reshape(-1,2)
        return weights(x[:,0])@x[:,1]
    a,b,c,d=map(E,a)
    return np.array([a-b,a-c,b+c-d-a])
def noise():
    tests=readfile('star/third.json')
    triples=[]
    noise=[]
    for key,src in [('s22','s30'),('t22','t30'),('s42','s30')]:
        prior=f'star/{src}to{key[1:]}'
        raw=np.load(prior+'_bridge.npz')['z']
        s=raw[-1].copy()
        s[:,:,:,1]+=np.load(prior+'_stein.npz')['control']
        dest=np.load('star/'+key+'_arms.npz')
        t=np.stack([dest[k] for k in ['s4_4','s8_4','s4_8','s8_8']])
        osc=tests[key]['forecast']['osc'][2]
        triples.append((key,src,raw[0],s,t,osc))
        for j in ('map','amplitude'):
            u=tests[key]['stein']['gains'][j]['value'][1]
            v=readfile('star/'+key+'_results.json')['gains'][j]['value'][1]
            noise.append([v,np.hypot(u,v)])
    def measure(sample=None,i=None):
        errors=[]
        for key,src,h,s,t,osc in triples:
            if src==sample:
                s=np.delete(s,i,axis=1)
                h=np.delete(h,i,axis=1)
            if key==sample:t=np.delete(t,i,axis=1)
            ref=contrast(t)
            a=contrast(h)
            b=contrast(s)
            errors.append(np.stack([a*osc/a[2]-ref,b-ref])[:,:2])
        e=np.array(errors)
        # Non-smooth absolute values are a descriptive scale only.
        mae=abs(e).mean(axis=(0,2))
        return np.r_[mae,mae[0]-mae[1],np.mean(e[:,0,:]**2-e[:,1,:]**2)]
    groups=['s30','t30','s22','t22','s42']
    drops=np.array([[measure(k,i) for i in range(24)] for k in groups])
    return dict(est=measure(),se=np.sqrt(np.sum(drops.var(axis=1,ddof=1),axis=0))*23/np.sqrt(24),
                abs_noise=np.mean(noise,axis=0)*np.sqrt(2/np.pi))
if __name__=='__main__':
    print(noise())
    save(folder/'noise.json',noise())
