"""Replay both holdouts and every screen with NumPy alone. E in units of t/site."""
import numpy as np
import csv
from pathlib import Path

def vectors(o,norm=None):
    ll,sg=o[...,0],o[...,1]
    if norm is None: norm=np.logaddexp.reduce(2*ll,axis=-1,keepdims=True)/2
    a=sg*np.exp(ll-norm)
    return a,norm
def signed(o):
    v,norm=vectors(o)
    a=v.sum(-1)
    return norm[...,0]+np.log(abs(a)),np.sign(a),(v*o[...,2]).sum(-1)/a,a*a

def paired(mat):
    # Per-chain sums allow arbitrary autocorrelation within a chain.
    assert np.isfinite(mat).all()
    a=mat.sum(0)
    z=a.sum(0)
    def estimates(v):
        x,w,y,u,c,d=np.moveaxis(v,-1,0)
        return np.stack([x/w,y/u,y/u-x/w,(y+c-d)/u-x/w],-1)
    avg=estimates(z)
    jack=estimates(z-a)
    se=np.std(jack,axis=0)*np.sqrt(len(a)-1)
    abl=mat[...,4]
    w=mat[...,[1,3]]
    ess=w.mean((0,1))**2/(w*w).mean((0,1))
    res=dict(draws=mat.shape[0],chains=mat.shape[1],host=avg[0],host_se=se[0],
             candidate=avg[1],candidate_se=se[1],delta=avg[2],delta_se=se[2],
             unsigned_delta=avg[3],unsigned_se=se[3],
             max_leave_one_chain_delta=max(jack[:,2]),host_ess_fraction=ess[0],
             candidate_ess_fraction=ess[1],max_abs_edge_share=abl.max()/abl.sum())
    for label,half in zip(['early','late'],np.split(mat,2,axis=0)):
        v=estimates(half.sum((0,1)))
        res[label+'_host']=v[0]
        res[label+'_delta']=v[2]
    return res

def measure(z,name,ly,a,mode):
    y=z[name+'_edge_o']
    x=z[name+'_o'][...,:y.shape[2],:]
    L=6*ly
    rows=z[name+'_edge_rows']
    j=(rows,np.arange(x.shape[1]))
    stride=int(z[name+'_edge_stride'])
    m=z[name+'_edge_m']
    assert len(rows)*stride==len(x)
    l,s,e,w=signed(x)
    q,t,h,_=signed(y)
    r=np.exp(-abs(l[j]-q))
    coef=stride*w[j]*(m[...,0]/L)*m[...,1]*s[j]*t*r/(1+r*r)
    ref={16:-.760047,32:-.758635}[ly]
    gx=np.tanh((e-ref)*L/1.5)
    gy=np.tanh((h-ref)*L/1.5)
    if mode=='shell':
        gx=z[name+'_shell_rx'];gy=z[name+'_shell_ry']
    f=1-a*gx
    edge=np.zeros_like(w)
    edge[j]=coef*(a*(gy-gx[j]))**2
    if mode=='shell':assert np.allclose(edge,z[name+'_shell_c']*a*a,rtol=1.e-10,atol=1.e-14)
    return np.stack([w*e,w,w*f*f*e+edge,w*f*f,abs(edge),edge],-1)

def orbit(z,name):
    o=z[name+'_o']
    v,norm=vectors(o)
    h=v*o[...,2]
    vf=np.fft.rfft(v,axis=-1)
    hf=np.fft.rfft(h,axis=-1)
    n=(vf.conj()*hf).real
    w=abs(vf)**2
    mult=np.array([1,2,2,2,1])/8
    assert np.max(abs(n@mult-(v*h).sum(-1)))<1.e-11
    assert np.max(abs(w@mult-1))<1.e-11
    assert v.shape==(48,24,8)
    for q in range(5):
        # Use the single component averaged on this orbit as the common comparator.
        r=np.stack([(v*h).sum(-1),np.ones_like(n[...,0]),n[...,q],w[...,q],np.ones_like(n[...,0]),np.ones_like(n[...,0])],-1)
        res=paired(r)
        for k in ('unsigned_delta','unsigned_se','max_abs_edge_share'):del res[k]
        yield dict(name=name,k=q,sector_probability=w[...,q].mean()*mult[q],**res)

def directions(z,name,project):
    o=z[name+'_o']
    a,norm=vectors(o)
    h=a*o[...,2]
    if project:
        a=a.sum(-1,keepdims=True);h=h.sum(-1,keepdims=True)
    n,w=(a*h).sum(-1),(a*a).sum(-1)
    for g in (0,1):
        plus,minus=[vectors(z[f'{name}_v{g}_{s}'],norm)[0] for s in [1,-1]]
        if project:
            plus=plus.sum(-1,keepdims=True);minus=minus.sum(-1,keepdims=True)
        for k,y in enumerate([(plus-minus)/.1,(plus+minus-2*a)/.005]):
            data=np.stack([n,w,(a*y).sum(-1),(h*y).sum(-1),(y*y).sum(-1)],-1)
            def stat(d):
                N,W,C,B,M=np.moveaxis(d,-1,0)
                length=np.sqrt(M/W-(C/W)**2)
                grad=2*(B/W-C*N/W**2)
                return np.stack([grad,length,grad/length],-1)
            t=data.sum((0,1))
            val=stat(t)
            se=stat(t-data.sum(0)).std(0)*np.sqrt(n.shape[1]-1)
            yield dict(name=name,projected=project,rotation=['common','opposite'][g],
                       parity=['odd','even'][k],grad=val[0],se=se[0],length=val[1],
                       grad_per_norm=val[2],per_norm_se=se[2],
                       max_norm_share=data[...,4].max()/t[-1])

def save(path,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def main():
    z=dict(np.load('runs.npz',allow_pickle=False))
    rows=[];sectors=[];grads=[];checks=[]
    for ly in [16,32]:
        name=f'{ly}_701'
        sectors.extend(orbit(z,name))
        for p in (False,True):grads.extend(directions(z,name,p))
        for seed in (701,735,791):
            tag=f'{ly}_{seed}'
            X=z[tag+'_x_X'];o=z[tag+'_o']
            assert X.shape[-1]==ly*6
            assert all(np.all(np.count_nonzero(X&b,-1)==ly*6*7//16) for b in [1,2])
            drift=np.max(abs(o[...,0,0]-z[tag+'_x_ll']))
            assert drift<1.e-6
            acc,err=z[tag+'_x_info']
            checks.append(dict(ly=ly,seed=seed,acceptance=acc,rebuild_error=err,
                 log_drift=drift,edges=z[tag+'_edge_rows'].size,max_abs_local_energy=np.max(abs(signed(o[...,:8 if ly==16 else 1,:])[2]))))
        for mode,a in [('local',.06),('local',.12),('shell',.06)]:
            mats=[]
            for seed in ([701,735,791] if mode=='local' else [735,791]):
                m=measure(z,f'{ly}_{seed}',ly,a,mode)
                if seed!=701:mats.append(m)
                rows.append(dict(ly=ly,mode=mode,alpha=a,seed=seed,**paired(m)))
            # Equal independent protocols except burn. Both have 20 whole chains.
            rows.append(dict(ly=ly,mode=mode,alpha=a,seed='holdout',**paired(np.concatenate(mats,axis=1))))
    for r in rows:
        print(r['ly'],r['mode'],r['alpha'],r['seed'],*(round(r[k]*1.e6,1) for k in ['delta','delta_se','unsigned_delta','unsigned_se']))
    save('estimates.csv',rows)
    save('sectors.csv',sectors)
    save('directions.csv',grads)
    save('diagnostics.csv',checks)
if __name__=='__main__':main()
