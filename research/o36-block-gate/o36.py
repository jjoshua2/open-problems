import numpy as np, json, itertools
rng=np.random.default_rng(20261224)
def ks(m):
    v=[]
    for n in range(0,20):
        shell=[(i,j) for i in range(-5,6) for j in range(-5,6) if i*i+j*j==n]
        if len(v)+len(shell)<=m: v+=shell
        if len(v)==m: break
    assert len(v)==m,(m,len(v)); return np.array(v,float)
def run(N,rs,chains,steps,thin):
    m=N//2; L=rs*np.sqrt(np.pi*N); K=ks(m)*2*np.pi/L
    beta=-0.5; sig=0.35*rs
    # pilot scale for s set after warmup below via fixed formula s=0.15*N*beta*4
    s=0.3
    def logpsi(X,arm):
        # X (C,N,2)
        C=X.shape[0]
        out=np.zeros(C)
        for spin in range(2):
            Y=X[:,spin*m:(spin+1)*m]
            ph=np.einsum('cnd,kd->cnk',Y,K)
            M=np.exp(1j*ph)/np.sqrt(N)
            sign,ld=np.linalg.slogdet(M)
            out+=ld  # |det| ; sign phase ignored (modulus)
        d=X[:,:,None,:]-X[:,None,:,:]; d-=L*np.round(d/L)
        r=np.sqrt((d*d).sum(-1))+np.eye(N)[None]*1e9
        # Jastrow
        out+=(-0.3*np.exp(-r/(0.5*rs))).sum(axis=(1,2))/2
        # local crowding field per electron
        w=np.exp(-(r*r)/(2*sig*sig)); np.fill_diagonal(w[0],0) if False else None
        w=w*(1-np.eye(N)[None])
        n=w.sum(-1)  # C,N
        raw_i=beta*(n-n.mean())**2  # per electron, mean over pilot approx const
        R=raw_i.sum(-1)
        if arm=='none': g=0*R
        elif arm=='global': g=s*np.arcsinh(R/s)
        elif arm=='block':
            # 2x2 spatial blocks, 4 translation shifts averaged; partition raw_i by electron position
            g=np.zeros(C)
            for sx in (0,L/4):
                for sy in (0,L/4):
                    bx=((X[:,:,0]+sx)%L>=L/2).astype(int); by=((X[:,:,1]+sy)%L>=L/2).astype(int)
                    b=bx*2+by
                    for bb in range(4):
                        Rb=(raw_i*(b==bb)).sum(-1)
                        g+= (s/4)*np.arcsinh(Rb/(s/4))/4
        return out+g, R
    def eloc(X,arm):
        # FD laplacian of logpsi + |grad|^2 ; potential MIC 1/r + bg const omitted (common)
        h=1e-3*rs; C=X.shape[0]
        lp0,_=logpsi(X,arm); lap=np.zeros(C); grad2=np.zeros(C)
        for i in range(N):
            for dim in range(2):
                Xp=X.copy(); Xp[:,i,dim]+=h; Xm=X.copy(); Xm[:,i,dim]-=h
                lpp,_=logpsi(Xp,arm); lpm,_=logpsi(Xm,arm)
                lap+=(lpp-2*lp0+lpm)/h**2; grad2+=((lpp-lpm)/(2*h))**2
        d=X[:,:,None,:]-X[:,None,:,:]; d-=L*np.round(d/L)
        r=np.sqrt((d*d).sum(-1))+np.eye(N)[None]*1e9
        V=(1/r).sum(axis=(1,2))/2
        return (-0.5*(lap+grad2)+V)/N
    results={}
    for arm in ('global','block'):
        X=rng.random((chains,N,2))*L
        lp,R=logpsi(X,arm); acc=0; tot=0; samples=[]
        step=0.18*rs
        for t in range(steps):
            i=t%N
            Y=X.copy(); Y[:,i]+=rng.normal(0,step,(chains,2)); Y%=L
            lq,_=logpsi(Y,arm)
            ok=np.log(rng.random(chains))<2*(lq-lp)
            X[ok]=Y[ok]; lp[ok]=lq[ok]; acc+=ok.sum(); tot+=chains
            if t>=steps//2 and t%thin==0: samples.append(X.copy())
        S=np.concatenate(samples)  # configs, chains interleaved? samples list each (chains,N,2)
        # chain id per config
        cid=np.tile(np.arange(chains),len(samples))
        E=eloc(S,arm)
        # paired reweight to other arm
        other='block' if arm=='global' else 'global'
        lp_self,_=logpsi(S,arm); lp_oth,R=logpsi(S,other)
        Eo=eloc(S,other)
        lw=2*(lp_oth-lp_self); lw-=lw.max(); w=np.exp(lw); ess=w.sum()**2/(w*w).sum()/len(w)
        results[arm]=dict(E=float(E.mean()),chain_se=float(np.std([E[cid==c].mean() for c in range(chains)],ddof=1)/np.sqrt(chains)),
            acc=float(acc/tot),nconf=int(len(S)),R_mean=float(R.mean()),R_std=float(R.std()),
            reweight_other_E=float((w*Eo).sum()/w.sum()),ess=float(ess),
            chain_means=[float(E[cid==c].mean()) for c in range(chains)])
        print(N,arm,results[arm],flush=True)
    # paired diff block-global via both reweightings + direct
    d_direct=results['block']['E']-results['global']['E']
    se_direct=np.hypot(results['block']['chain_se'],results['global']['chain_se'])
    d_rw1=results['global']['reweight_other_E']-results['global']['E']  # block-global from global bank
    d_rw2=results['block']['E']-results['block']['reweight_other_E']
    return dict(N=N,rs=rs,results=results,d_direct_Ha_e=d_direct,se_direct_Ha_e=float(se_direct),
                d_reweight_from_global=d_rw1,d_reweight_from_block=d_rw2)
out=[run(26,10.0,16,4000,40),run(74,10.0,8,2000,40)]
json.dump(out,open('results.json','w'),indent=1)
print(json.dumps(out,indent=1))
