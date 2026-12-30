"""Equal-CPU screen of three fixed variational families on frozen projected hosts."""
from pilot import *
import sys, os, pathlib, hashlib
cpu=time.process_time
C=24
BUDGET=64. # CPU seconds per arm per stage excluding identical sampling
STEPS=864
EDGES={1:8,2:8,3:2}
def log(tag,**kwargs):
    print(tag,json.dumps(kwargs,allow_nan=False,default=lambda x:x.tolist()),flush=True)
def parity(n,pc,t,m,s,w):
    x,out=reference(n)
    b=np.fromfile(f'{n}state.dat',dtype='<i4',count=384,offset=40).reshape(2,192)
    idx=[]; i=0
    while i<len(x):
        idx.append(i)
        i+=1+np.sum(x[i,b[0]]!=x[i,b[1]])
    assert i==len(x) and len(idx)==48
    # Rebuild each signed local contribution independently from archived rows.
    z=act(x[idx],pc,2,2,32)
    a=act(x[idx],pc,3,1,33)
    err=np.zeros(4)
    for row,i in enumerate(idx):
        end=idx[row+1] if row+1<len(idx) else len(x)
        h=out[i,5]-m
        r=.5*np.exp(out[i+1:end,0]-out[i,0])*out[i+1:end,1]*out[i,1]*out[i,4]/out[i+1:end,4]
        u,v=out[i:end,2],out[i:end,3]
        q=.25*(u-pc[0])/pc[1]
        f=q*q/(1+q*q)
        g=f*q
        d=4*out[i:end,5]/192
        Y=lambda a:h*a[0]+r@a[1:]
        ref=np.array([Y(v),Y(f),Y(g),Y(d)])
        got=np.array([a[row,26],z[row,13],z[row,14],z[row,18]])/z[row,0]
        err=np.maximum(err,abs(got-ref)/(1+abs(ref)))
    # Full vs sampled control images with every edge included.
    full=act(x[idx[:4]],pc,2,0,40)
    drift=abs(full[:,27:31]-full[:,54:]).max()
    log('CHECK',n=n,scaled_error=err,exact_control_drift=drift)
    assert max(err)<1.e-4 and drift<1.e-5
def design(raw):
    x=raw[:,:27]; y=raw[:,27:54]; sample=raw[:,54:]
    return x,y,sample
def corrected(raw,control):
    x,y,sample=design(raw)
    return x,y+(y[:,:4]-sample)@control
def train(raw,arm,parent):
    x,y,sample=design(raw)
    # Linear control variate for sampled edges. Estimate in training only.
    M=np.zeros((4,27))
    M[:,4:]=np.linalg.lstsq(x[:,:4],x[:,4:],rcond=1.e-6)[0]
    x,y=corrected(raw,M)
    A=np.eye(27)
    A[:,0]=parent
    end={1:15,2:26,3:27}[arm]
    ids=[0,1,2]+([26] if arm==3 else list(range(4,end)))
    Q=[]
    for k in ids[:3]:
        z=A[:,k].copy()
        for q in Q:z-=q*np.mean((x@q)*(x@z))
        Q.append(z/np.sqrt(np.mean((x@z)**2)))
    B=np.array(Q).T
    D=A[:,ids[3:]]
    D-=B@((x@B).T@(x@D)/len(x))
    D/=np.maximum(np.sqrt(np.mean((x@D)**2,axis=0)),1.e-8)
    eig,R=np.linalg.eigh((x@D).T@(x@D)/len(x))
    keep=eig>max(1.e-8,eig[-1]*.002)
    L=np.column_stack([B,D@(R[:,keep]/np.sqrt(eig[keep]))])
    Z=x@L
    assert np.max(abs(Z.T@Z/len(x)-np.eye(Z.shape[1])))<1.e-6
    H=Z.T@(y@L)/len(x)
    H[:3,3:]=H[3:,:3].T
    H[0,:]=H[:,0]
    H=(H+H.T)/2
    H[1:,1:]+=.20*np.eye(len(H)-1)
    val,U=np.linalg.eigh(H)
    assert abs(U[0,0])>.85, (val,U[0])
    coeff=L@U[:,0]*np.sign(U[0,0])*np.sqrt(np.mean((x@parent)**2))
    return dict(weights=coeff,control=M,rank=L.shape[1],overlap=abs(U[0,0]))
def observe(raw,fit,parent,n,m):
    x,y=corrected(raw,fit['control'])
    # Use Hermiticity for the parent cross term. No clipping or estimated
    # pilot correction is applied to the parent energies themselves.
    a=x@parent; b=y@parent
    v=x@fit['weights']; g=y@fit['weights']
    p=x[:,3]; q=y[:,3]
    val=a*b+2*(v-a)*b+(v-a)*(g-b)
    rawval=v*g
    return np.stack([a*b,a*a,p*q,p*p,val,v*v,rawval],axis=1)
def jack(a,n,m):
    l=a.reshape(-1,C,7).sum(0)
    full=l.sum(0)
    def measures(t):
        k=t[...,0]/t[...,1]; prev=t[...,2]/t[...,3]
        e=t[...,4]/t[...,5]; raw=t[...,6]/t[...,5]
        return np.stack([(k+m)/n,(prev+m)/n,(e+m)/n,(e-k)*1e6/n,
                        (e-prev)*1e6/n,(raw+m)/n],axis=-1)
    rep=measures(full-l)
    mu=measures(full)
    se=rep.std(0)*np.sqrt(C-1)
    influence=abs(a[:,4]-a[:,5]*(full[4]/full[5]))
    influence=np.sort(influence)[::-1]
    k=int(np.sqrt(len(a)))
    hill=1/np.mean(np.log(influence[:k]/influence[k]))
    return dict(values=mu,se=se,ess=full[5]**2/(a[:,5]@a[:,5])/len(a),hill=hill,
                max_share=(influence[0]/np.linalg.norm(influence))**2,
                omissions=rep[:,4],chains=l)
def block(x,pc,arm,seed):
    count=0; elapsed=0.; chunks=[]
    while count<x.shape[0] and elapsed<BUDGET:
        t=cpu()
        z=act(x[count:count+4].reshape(-1,n),pc,arm,EDGES[arm],seed+count)
        chunks.append(z)
        elapsed+=cpu()-t
        count+=4
    return np.concatenate(chunks),elapsed
def run(n):
    t,m,s,w=bind(n)
    parent=np.zeros(27)
    parent[:3]=[1,-t,s]
    anchorSeed=711000+n
    r,_,_=draw(n,C,anchorSeed,128)
    pc=cal(r,m)
    parity(n,pc,t,m,s,w)
    log('STAGE',n=n,pc=pc)
    record=dict(n=n,pc=pc,stages=[],parent=parent)
    models={}
    for stage in range(3):
        seed=810000+100*n+stage
        start=cpu()
        r,x,stats=draw(n,C,seed,STEPS)
        x=np.ascontiguousarray(x.transpose(1,0,2))
        sam=cpu()-start
        stage_log=dict(seed=seed,shared=sam,accept=stats[:,2:4].sum()/(C*STEPS*n*2),arms={})
        log("STAGE",stage=stage,shared=sam,seed=seed)
        for offset in range(3):
            arm=1+(offset+stage)%3
            seed2=910000+10000*stage+100*n+arm*1000
            d,cost=block(x,pc,arm,seed2)
            delta=np.max(abs(d[:,1]/d[:,0]+m-r[:,:,0].T.reshape(-1)[:len(d)]))
            assert delta<1.e-4,delta
            st=cpu()
            if stage==0:models[arm]=train(d,arm,parent)
            fit=models[arm]
            vals=observe(d,fit,parent,n,m)
            res=jack(vals,n,m)
            post=cpu()-st
            log("RESULT",stage=stage,n=n,arm=arm,count=len(d),cpu=cost,post=post,rank=fit['rank'],
                overlap=fit['overlap'],**{k:v for k,v in res.items() if k not in ('omissions','chains')})
            stage_log['arms'][arm]=dict(count=len(d),cpu=cost,post=post,drift=delta,**res)
        record['stages'].append(stage_log)
        record['models']=models
        pathlib.Path(f'result{n}.json').write_text(json.dumps(record,default=lambda x:x.tolist(),allow_nan=False))
    for arm in models:
        print('MODEL',arm,json.dumps(models[arm]['weights'].tolist()),flush=True)
if __name__=='__main__':
    n=int(sys.argv[1])
    run(n)
