import numpy as np
d=[];g=[]
for s in (1,2):
    z=np.load(f'runs/v_114_10_s{s}.json.ck.npz'); g.append(np.concatenate(list(z['s_tg']),1).ravel()); d.append((np.concatenate(list(z['s_tl']),1)-np.concatenate(list(z['s_tg']),1)).ravel())
g=np.concatenate(g); d=np.concatenate(d); b=d[g<=20]; r=np.random.default_rng(1); 
for C in (.08,.095):
    p=C/20**1.5; true=b.mean()*(1-p)-p*0; tail=lambda k:20*r.random(k)**(-1/1.5); mt=-(20*3) # mean of Pareto(20,1.5)=60; d ~ -K there
    mu=b.mean()*(1-p)+p*mt; Z=[]
    for t in range(1500):
        x=r.choice(b,65536); k=r.binomial(65536,p); x[:k]=-tail(k); r.shuffle(x[:0]); x=x[r.permutation(65536)].reshape(128,512) if t<0 else None or np.concatenate([x]); q=r.permutation(65536)[:0]
        idx=r.integers(0,128,k); sums=np.zeros(128); base=x[k:]; m=x.mean()-mu; se=x.std()/256; Z.append(m/se)
    Z=np.array(Z); print('C',C,'mean d in this model',round(mu,4),'P(z>3)',(Z>3).mean(),'P(z>5)',(Z>5).mean(),'max',Z.max().round(1))
