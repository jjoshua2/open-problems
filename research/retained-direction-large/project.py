"""Reset versus history on fixed response spaces, independently held out by seed."""
import json, sys, hashlib
from pathlib import Path
import numpy as np

def data(cell,seed):
    spin=cell in [64,96]
    sub='sp' if spin else 'hu'
    raw=np.load(f'{sub}/{cell}-{seed}.npz')
    meta=json.loads(str(raw['info']))
    chains=meta['chains']
    if spin:
        state=np.load(f'sp/{cell}.npz')
        host=raw['o'].reshape(-1,6)
        b=raw['bonds']
        phi=raw['features'].reshape(len(host),2,len(b))
        # Tie bonds by the magnitude of the frozen pair orbital. Treat ties identically.
        codes=np.round(abs(state['f'][b[:,0],b[:,1]]),6)
        _,rank=np.unique(codes,return_inverse=True)
        groups=np.eye(12)[rank*12//(max(rank)+1)]
        a,h=phi[:,0]@groups,phi[:,1]@groups
        v=host[:,5]
        fac=host[:,3]
        np.testing.assert_allclose(fac,1-state['t']*(host[:,0]-state['m'])+state['s']*v,atol=1e-10)
        x=np.column_stack([np.ones(len(v)),a,v])/fac[:,None]
        y=np.column_stack([host[:,0],h,raw['basis'].ravel()])/fac[:,None]
        el=host[:,4]
        np.testing.assert_allclose(y[:,0]-state['t']*(h.sum(1)/fac-state['m']*y[:,0])+state['s']*y[:,-1],el,atol=1e-5)
        n=cell
        meta['group']=groups.argmax(1).tolist()
        meta['checkpoint']=hashlib.sha256(Path(f'sp/{cell}.npz').read_bytes()).hexdigest()
    else:
        state=np.load(f'hu/{cell}/state.npz')
        # Rescale whole density, spin, hopping and pair channels, keeping all tied configurations.
        cuts=[0,7,14,21,28,38,44,54,64,70,86,102,118,128]
        groups=np.eye(13)[np.searchsorted(cuts[1:],np.arange(128),side='right')]
        proj=np.tile(groups,(6,1))*state['coef'][:,None]
        x=raw['f']@proj/raw['factor'][:,None]
        y=raw['h']@proj/raw['factor'][:,None]
        el=raw['el']
        n=64
        np.testing.assert_allclose(x.sum(1)+state['c0']/raw['factor'],1,atol=1e-8)
        np.testing.assert_allclose(y.sum(1)+state['c0']*raw['e']/raw['factor'],el,atol=1e-7)
        meta['cuts']=cuts
    return np.column_stack([np.ones(len(el)),x]),np.column_stack([el,y]),n,chains,meta

def fit(x,y,n,history):
    # Orthonormalize against the parent and drop near-null directions.
    m=x.shape[1]
    t=np.eye(m)
    t[0,1:]=-x[:,1:].mean(0)
    z=x@t
    s=np.sqrt(np.mean(z[:,1:]**2,axis=0))
    t[:,1:]/=np.maximum(s,1.e-8)
    v=x@t[:,1:]
    d,q=np.linalg.eigh(v.T@v/len(v))
    valid=d>d[-1]*.002
    t=np.column_stack([t[:,0],t[:,1:]@(q[:,valid]/np.sqrt(d[valid]))])
    z=x@t
    np.testing.assert_allclose(z.T@z/len(z),np.eye(z.shape[1]),atol=1.e-7)
    h=z.T@(y@t)/len(z)
    # Use Hermiticity to measure the parent cross terms with its local energy.
    h[0,:]=h[:,0]
    h=(h+h.T)/2
    # Identical small stabilizer in both arms. Report unpenalized held-out energies.
    h[1:,1:]+=np.eye(len(h)-1)*(.1 if n in (64,96) and m==15 else .5)
    a=np.eye(len(h))[0]
    prev=None
    out=[]
    for step in range(6):
        a=a/np.linalg.norm(a)
        val=a@h@a
        r=h@a-val*a
        norm=np.linalg.norm(r)
        if norm>1e-12:
            r/=norm
            b=[a,r]
            if history and prev is not None:
                p=prev-a*(prev@a)-r*(prev@r)
                if np.linalg.norm(p)>1e-10:
                    b.append(p/np.linalg.norm(p))
            b,_=np.linalg.qr(np.array(b).T)
            assert np.max(abs(b.T@b-np.eye(b.shape[1])))<1e-12
            vec=np.linalg.eigh(b.T@h@b)[1][:,0]
            prev,a=a,b@vec
            if a[0]<0: a=-a
        a=a/np.linalg.norm(a)
        c=t@a
        assert a[0]>.7 and a@h@a<=val+1e-9
        out.append(dict(coef=c.tolist(),penalized_change=(a@h@a-h[0,0])/n,
                        projected_residual=norm,rank=len(h)))
    return out

def measure(x,y,n,chains,arms):
    # Rescale by training overlap only (fit already normalized). Delete one entire chain.
    e=y[:,0]
    def block(a):
        z=a.reshape(chains,-1).mean(1)
        return np.r_[z.mean(),(z.sum()-z)/(chains-1)]
    def jk(z):
        return [float(z[0]/n),float(z[1:].std()*np.sqrt(chains-1)/n)]
    base=block(e)
    out=dict(parent=jk(base))
    effects={}
    for mode,traj in arms.items():
        out[mode]=[]
        effects[mode]=[]
        for row in traj:
            c=np.array(row['coef'])
            d=x@c-1
            hd=y@c-e
            norm=block((1+d)**2)
            diff=(2*block(d*e)+block(d*hd)-base*block(2*d+d*d))/norm
            raw=block((1+d)*(e+hd))/norm-base
            weights=(1+d)**2
            eff=weights.mean()**2/np.mean(weights**2)
            effects[mode].append(diff)
            out[mode].append(dict(paired=jk(diff),raw=jk(raw),energy=jk(base+diff),
                                  weight_ess_fraction=eff,max_weight_fraction=weights.max()/weights.sum()))
    out['history_minus_reset']=[jk(h-r) for h,r in zip(effects['history'],effects['reset'])]
    return out

def run(cell):
    spin=cell in (64,96)
    tr=14901 if spin else 15901
    x,y,n,ch,info=data(cell,tr)
    arms={k:fit(x,y,n,k=='history') for k in ('history','reset')}
    np.testing.assert_allclose(arms['history'][0]['coef'],arms['reset'][0]['coef'])
    print('fit',cell,'parent',y[:,0].mean()/n, 'loss',[[round(a['penalized_change']*1e6,3) for a in arms[k]] for k in arms])
    out=dict(cell=cell,train=info,fits=arms,tests=[])
    Path(f'fit-{cell}.json').write_text(json.dumps(out,indent=2)+'\n')
    for seed in ([14902,14903] if spin else [15902]):
        if not Path(f'{"sp" if spin else "hu"}/{cell}-{seed}.npz').is_file():continue
        x,y,n,ch,info=data(cell,seed)
        test=measure(x,y,n,ch,arms)
        print(cell,seed,'parent',test['parent'],'history',test['history'][-1],'h-r',test['history_minus_reset'][-1],flush=True)
        out['tests'].append(dict(info=info,result=test))
    Path(f'result-{cell}.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    for cell in map(int,sys.argv[1:]):
        run(cell)
