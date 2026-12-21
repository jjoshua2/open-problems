"""How much apparent long-wave response does a noisy finite bank yield?"""
from analyze import *
from itertools import permutations,combinations
def ringtest():
    ang=np.arange(6)*np.pi/3
    j,k,l=np.array(list(permutations(range(6),3))).T
    count=0;error=0.
    for a,b in combinations(range(6),2):
        for p in [2,4]:
            s=np.full(6,-1 if p==2 else 1);s[[a,b]]*=-1
            assert (s==1).sum()==p
            for m in (1,2,4):
                f=abs(s@np.exp(1j*m*ang))**2
                d=(s[j]*s[k]*s[l])@np.cos(m*(ang[j]-ang[k]))
                error=max(error,abs(f-8*(1+np.cos(m*(b-a)*np.pi/3))),abs(d-s.sum()*(f-4)))
                if m==2:error=max(error,abs(d-24*np.sign(p-3)*int(b-a==3)))
            count+=1
    assert error<1e-11
    return dict(cases=count,error=error)
def test(tag):
    z=np.load(cache/('metric'+tag+'.npz'))
    idx=np.r_[0:4,5:8];f=z['f'][:,idx];n=int(z['n'])
    q=z['q'][:,idx][:,:,idx]
    a=np.load(cache/('ring'+tag+'.npy'))
    m,l=z['e'].shape
    assert m==16
    random=np.random.default_rng(20261221)
    samples=[]
    for trial in range(512):
        ids=(np.arange(m)[:,None]*l+np.array([random.choice(l,64,replace=False) for _ in range(m)])).ravel()
        v=f[ids];v=v-v.mean(0);G=q[random.choice(ids,32,replace=False)].mean(0)
        h=a[ids];cnt=h[:,:,0]
        ll=[]
        perm=random.permutation(len(h))
        for t in [h[:,:,1]-h[:,:,2],h[:,:,1]]:
            b=2*((t-cnt*(t.mean(0)/cnt.mean(0)))/cnt.mean(0))@[-1,1]
            ll.extend([b,b[perm]])
        g=np.array(ll)@v/len(h)
        def proj(sel):
            p=g[:,sel]
            return 2*n*np.sum(p*np.linalg.solve(G[sel,sel],p.T).T,axis=1)
        all7=proj(slice(None));lr=proj(slice(4,None))
        samples.append(np.stack([lr/all7,lr,all7],1))
    res={}
    for key,v in zip(['exchangeAdjusted','shuffled','raw','rawShuffled'],np.array(samples).transpose(1,0,2)):
        res[key]=dict(quantile=np.percentile(v[:,0],[5,50,95]).tolist(),over90=np.mean(v[:,0]>=.90),medianLR=np.median(v[:,1]),medianBoth=np.median(v[:,2]))
    print(tag,[(k,round(d['over90'],3),round(d['quantile'][1],3)) for k,d in res.items()])
    return res
if __name__=='__main__':
    result=dict(ideal=ringtest(),thin={t:test(t) for t in ['bare26_20','bare26_30','bare26_40','star74','bare114_30']})
    (out/'noise.json').write_text(json.dumps(result,indent=1))
