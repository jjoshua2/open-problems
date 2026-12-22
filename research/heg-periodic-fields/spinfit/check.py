from run import *
import trial,updates
def record(a,row):
    t=np.array(row['t']);p=propose(a,row);last=a.l
    return dict(coeff=np.r_[t[:31],p[len(a.p)-4]].tolist(),shape=p[len(a.p)-3:len(a.p)].tolist(),n=a.n,
        dimension=a.d,offsetPerParticle=row['offset']/a.n,bands=a.bands[:last],charge=t[a.C[:last]].tolist(),spin=t[a.S[:last]].tolist())
def verify(a,tag):
    rec=trial.weights(tag);f=trial.factor(rec);m=model(a)
    q=np.array(get(tag)['params']);y=bank(tag);x=y[0,:6,7:].reshape(-1,a.n,a.d)
    p=q.copy();p[len(a.p)-4]=0.
    A=m.ev(p,x);Z=m.ev(q,x)
    out=dict(native=max(abs(Z[:,0]-A[:,0]-np.array([f(t) for t in x]))))
    if a.d==2:
        sl=trial.make_square(a.n)
        b,c=np.array([sl(t*a.r) for t in x]).T
        assert np.all(b==Z[:,2])
        out['full']=max(abs(c-Z[:,0]))
        t=x[0].copy();t[[1,4]]=t[[4,1]];t[8,0]+=2*np.pi/a.k
        b1,c1=sl(a.r*t);assert b1==-b[0];out['swapPeriod']=abs(c1-c[0])
    rng=np.random.default_rng(175000+a.n)
    for label in ['nativeCache','withSpin']:
        if label=='withSpin':
            rec['spin']=rng.normal(size=len(rec['spin'])).tolist();f=trial.factor(rec)
        t=x[0].copy();h=updates.Cache(t,rec);err=0.;old=f(t)
        for j in range(160):
            i=rng.integers(a.n);q=t.copy();q[i]+=rng.normal(size=a.d)*(.35 if j%6 else 5.)
            new=f(q);go=j%4!=2;err=max(err,abs(h.move(i,q[i],go)-(new-old)))
            if go:t,old=q,new
            err=max(err,abs(np.arcsinh(h.raw)-old))
        out[label]=err
    assert max(out.values())<1.e-7,out
    print(tag,out,flush=True);return out
if __name__=='__main__':
    cases={tag:initcase(id) for tag,id in [('P30S74','S74'),('P30S114','S114'),('D50B90','B90'),('U58B90','B90'),('profileB90','B90')]}
    objects={tag:record(a,get('verify'+tag)['row']) for tag,a in cases.items()}
    Path('spinfit/weights.json').write_text(json.dumps(objects,indent=1)+'\n')
    put('portable',{k:verify(a,k) for k,a in cases.items()})
