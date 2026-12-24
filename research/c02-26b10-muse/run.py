import numpy as np, jax.numpy as jnp, json, time, sys
import eval26 as E
NCH=48; L=E.Lphys
class Samp:
    def __init__(s,th,rng,sigma=1.1):
        s.rng=rng; s.sigma=sigma
        side=int(np.ceil(np.sqrt(E.N)))
        grid=np.array([(i%side,i//side) for i in range(E.N)],float)
        s.x=np.stack([(grid/side*L+rng.normal(0,5.0,size=(E.N,2)))%L for _ in range(NCH)])
        s.la=np.array(E.logabs_batch(jnp.asarray(th),jnp.asarray(s.x.reshape(NCH,-1))))
        s.acc=s.att=0
    def sweep(s,th):
        prop=(s.x+s.rng.normal(0,s.sigma,size=s.x.shape))%L
        la=np.array(E.logabs_batch(jnp.asarray(th),jnp.asarray(prop.reshape(NCH,-1))))
        ok=np.log(s.rng.uniform(size=NCH))<2*(la-s.la)
        s.x[ok]=prop[ok]; s.la[ok]=la[ok]; s.acc+=int(ok.sum()); s.att+=NCH
    def sweep1(s,th,sigma=4.5):
        for i in range(E.N):
            prop=s.x.copy(); prop[:,i,:]=(prop[:,i,:]+s.rng.normal(0,sigma,size=(NCH,2)))%L
            la=np.array(E.logabs_batch(jnp.asarray(th),jnp.asarray(prop.reshape(NCH,-1))))
            ok=np.log(s.rng.uniform(size=NCH))<2*(la-s.la)
            s.x[ok]=prop[ok]; s.la[ok]=la[ok]; s.acc+=int(ok.sum()); s.att+=NCH
    def collect(s,th,rounds,stride):
        xs=[]
        for r in range(rounds):
            for _ in range(stride): s.sweep(th)
            xs.append(s.x.reshape(NCH,-1).copy())
        return np.stack(xs)

def train(iters=14):
    rng=np.random.default_rng(20261224); th=E.TH0.copy()
    samp=Samp(th,rng); t=time.time()
    for _ in range(250): samp.sweep(th)
    print('burn acc',round(samp.acc/max(samp.att,1),3),'t',round(time.time()-t),flush=True)
    hist=[]; ths=[]
    for it in range(iters):
        t=time.time(); samp.acc=samp.att=0
        X=samp.collect(th,6,8)
        Ev,O,la=E.eloc_O(th,X.reshape(-1,2*E.N))
        Oc=O-O.mean(0); Ec=Ev-Ev.mean(); S=Oc.T@Oc/len(Ev); b=Oc.T@Ec/len(Ev)
        ridge=0.005 if it<5 else 0.002
        A=S+ridge*np.diag(np.maximum(np.diag(S),1e-12))
        delta=-2.5*np.linalg.solve(A,b)
        norm=float(np.sqrt(max(delta@S@delta,0)))
        if norm>0.35: delta*=0.35/norm; norm=0.35
        th=th+delta; ths.append(th.copy())
        samp.la=np.array(E.logabs_batch(jnp.asarray(th),jnp.asarray(samp.x.reshape(NCH,-1))))
        E2=Ev.reshape(6,NCH)/E.N*1e6
        st=dict(it=it,E=float(Ev.mean()/E.N*1e6),se=float(E2.mean(0).std(ddof=1)/np.sqrt(NCH)),
                acc=float(samp.acc/max(samp.att,1)),norm=norm,wall=round(time.time()-t,1))
        hist.append(st); print(json.dumps(st),flush=True)
        np.savez('ckpt.npz',th=th,avg=np.mean(ths[-5:],axis=0),x=samp.x)
        json.dump(hist,open('train_hist.json','w'),indent=1)
        if st['acc']<0.2: samp.sigma*=0.8
        elif st['acc']>0.55: samp.sigma*=1.2
    print('TRAIN DONE',flush=True)

def fresh(th,seed,rounds=24):
    rng=np.random.default_rng(seed); samp=Samp(th,rng)
    for _ in range(180): samp.sweep(th)
    for _ in range(4): samp.sweep1(th)
    xs=[]
    for r in range(rounds):
        samp.sweep1(th); xs.append(samp.x.reshape(NCH,-1).copy())
        print('collect',r+1,flush=True)
    return np.stack(xs)

def analyze(X,th_c,th_p,label):
    rounds=X.shape[0]; xf=X.reshape(-1,2*E.N)
    Ec,_,lac=E.eloc_O(th_c,xf); Ep,_,lap=E.eloc_O(th_p,xf)
    Ec=Ec.reshape(rounds,NCH)/E.N*1e6; Ep=Ep.reshape(rounds,NCH)/E.N*1e6
    lac=lac.reshape(rounds,NCH); lap=lap.reshape(rounds,NCH)
    def rw(Ev,dl):
        w=np.exp(2*(dl-dl.max(0,keepdims=True)))
        return np.sum(w*Ev,0)/np.sum(w,0),float(w.mean()**2/(w**2).mean())
    cand_rw,ess_c=rw(Ec,lac-lap); par_rw,ess_p=rw(Ep,lap-lac)
    r=dict(label=label,E_cand=float(Ec.mean()),se_cand=float(Ec.mean(0).std(ddof=1)/np.sqrt(NCH)),
      E_par=float(Ep.mean()),se_par=float(Ep.mean(0).std(ddof=1)/np.sqrt(NCH)),
      gain_from_par=float((Ep.mean(0)-cand_rw).mean()),se_gain_from_par=float((Ep.mean(0)-cand_rw).std(ddof=1)/np.sqrt(NCH)),ess_cand=ess_c,
      gain_from_cand=float((par_rw-Ec.mean(0)).mean()),se_gain_from_cand=float((par_rw-Ec.mean(0)).std(ddof=1)/np.sqrt(NCH)),ess_par=ess_p,
      dl_std=float((lac-lap).std()))
    print(json.dumps(r),flush=True); return r

def paired(rounds=24):
    d=np.load('ckpt.npz'); th=d['avg']; th_p=E.TH0
    Xp=fresh(th_p,777101,rounds); r1=analyze(Xp,th,th_p,'from_parent')
    Xc=fresh(th,777102,rounds); r2=analyze(Xc,th,th_p,'from_cand')
    np.savez('paired_configs.npz',Xp=Xp,Xc=Xc)
    gain=np.mean([r1['gain_from_par'],r2['gain_from_cand']])
    se=np.hypot(r1['se_gain_from_par'],r2['se_gain_from_cand'])/2
    out=dict(from_parent=r1,from_cand=r2,gain=float(gain),gain_se=float(se),
             E_cand=float(np.mean([r1['E_cand'],r2['E_cand']])),E_par=float(np.mean([r1['E_par'],r2['E_par']])),
             queued=-85510.677,listed=-85336.25)
    json.dump(out,open('paired_result.json','w'),indent=1); print(json.dumps(out,indent=1),flush=True)

if __name__=='__main__':
    if sys.argv[1]=='train': train(int(sys.argv[2]) if len(sys.argv)>2 else 14)
    elif sys.argv[1]=='paired': paired(int(sys.argv[2]) if len(sys.argv)>2 else 24)
    elif sys.argv[1]=='smoke':
        rng=np.random.default_rng(1); samp=Samp(E.TH0,rng)
        for _ in range(50): samp.sweep(E.TH0)
        X=samp.collect(E.TH0,2,4).reshape(-1,52)
        Ev,O,la=E.eloc_O(E.TH0,X)
        print('E uHa/e',Ev.mean()/E.N*1e6,'std',Ev.std()/E.N*1e6,'acc',samp.acc/samp.att)
