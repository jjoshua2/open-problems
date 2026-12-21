from distinct import *
import ast
tags=['14_30-2','14_60-1','14_90-1']
def record(t):return json.load(open('melt/data/distinct'+t+'.json'))
def r(t):return int(t[3:5])
def legs(t):
    z=record(t)
    return np.exp(np.array(z['D'])@np.log(14+np.array(z['mu'][:8]))*.5)
for item in tags:
    g=start(item[:5])[0]
    z=np.load(cache/('walk'+item+'.npz'))
    X=z['x'][:,::2].reshape(-1,42)
    E=z['e'].reshape(32,1280)[16:,::2].flatten()
    F=[];Q=[]
    for b in chunks(X,128):
        a,names=features(g,b);F.append(a[:,:,0].copy())
        G=a[:,:,1:];Q.append((5e5/14/g.r**2)*(G@G.transpose(0,2,1)))
    F=np.vstack(F);Q=np.vstack(Q)
    fit=record(item);D=np.array(fit['D']);mu=np.array(fit['mu'])
    F-=mu[8:]+D@mu[:8]+14
    m=len(E)
    train=F[:m];trainQ=Q[:m]
    et=z['e'].reshape(32,1280)[:16,::2].flatten()
    et-=et.mean()
    F=F[m:];Q=Q[m:]
    def tab(a,b):return np.stack([a,b],1).reshape(16,-1,2)
    ref=tab(np.ones(len(E)),E)
    def score(w):
        y=F@w; a=1+2*y+2*y*y
        q=np.einsum('i,bij,j->b',w,Q,w)
        return tab(a,a*E+q*(1+2*y)**2/a)
    ans={}
    for src in tags:
        if src==item:continue
        w=np.array(record(src)['models']['raw']['w'][8:])
        v=train@w
        s=(v*v).mean();b=(v*et).mean()
        d=(et*v*v).mean()+w@trainQ.mean(0)@w
        t=-2*b/(d+np.hypot(d,2*b*np.sqrt(s)))
        T=score(w*t)
        ans[src+'ray']=dict(gain=pair(ref,T),ess=T[:,:,0].mean()**2/(T[:,:,0]**2).mean(),scale=t,b=b,d=d,s=s)
        ratio=r(item)/r(src)
        normalized=legs(src)/legs(item)
        for k,t in [('unchanged',1.),('sqrt',np.sqrt(ratio)),('linear',ratio),('fourthirds',ratio**(4/3)),('whiten',normalized),('whiten_sqrt',normalized*np.sqrt(ratio)),('charge',np.where(np.arange(len(w))<6,ratio,1.))]:
            T=score(w*t)
            ans[src+k]=dict(gain=pair(ref,T),ess=T[:,:,0].mean()**2/(T[:,:,0]**2).mean())
    print(item,[(k,round(t['gain'][0],3)) for k,t in ans.items()],flush=True)
    Path('melt/data/transfer'+item+'.json').write_text(json.dumps(ans,indent=1))
