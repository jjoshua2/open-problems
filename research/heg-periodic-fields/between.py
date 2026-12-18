"""Exploratory changes of dimension, size, and spin. No target energies for centering."""
from validate import *
def cross(item,others):
 g=Gas(*map(int,item.split('_')))
 # A short pilot fixes the additive constant before applying the nonlinear limiter.
 mu=features(g,bank(g,21000)[:,:8,7:])[:,:,0].mean(0)
 models={}
 for key in others:
    n,r=map(int,key.split('_'));m=source(n,r).copy()
    m[-1]=-m[:-1]@mu
    models[key]=m
    if (n==14)!=(g.n==14):
        models[key+'_cusp']=m*(g.r/r)*(2 if n==14 else .5)
    if g.u==g.n and n%2==0:
        m=m.copy()
        for i in range(4):
            j=i*11
            m[j]=.5*(m[j]+m[j+1])
            m[j+5]=.25*(m[j+5]+m[j+6]+2*m[j+7])
        m[-1]=-m[:-1]@mu
        models[key+'_blind']=m
 y=np.concatenate([bank(g,s)[:,::4] for s in (31000,41000)])
 ans=[]
 for a in chunks(y):
    z=features(g,a[:,7:]);C=np.stack(list(models.values()),axis=1)
    t=(z.transpose(0,2,1)@C[:-1]).transpose(0,2,1)
    t[:,:,0]=np.tanh(t[:,:,0]+C[-1]);t[:,:,1:]*=1-t[:,:,:1]**2
    ans.append(np.stack([t[:,:,0],np.sum(t[:,:,1:]**2,2)*5e5/g.n/g.r**2],2))
 d=np.concatenate(ans).reshape(*y.shape[:2],-1,2)
 out={}
 for i,k in enumerate(models):
    a,z=assess(g,y,np.concatenate([np.zeros_like(d[:,:,:1])]*2+[d[:,:,i:i+1]],axis=2))
    out[k]=dict(gain=a['gain'][0],se=a['se'][0],ess=a['weights_ess'][2],start=a['start_z'][0],time=a['time_z'][0],bias=models[k][-1])
 print(item,[(k,round(v['gain'],2),round(v['se'],2)) for k,v in out.items()],flush=True)
 return out
if __name__=='__main__':
 routes={'14_30':['26_20','42_20'],'26_20':['14_30','42_20'],'42_20':['14_30','26_20'],'21_30':['37_30','26_20','14_30'],'37_30':['21_30','42_20','14_30']}
 json.dump({i:cross(i,q) for i,q in routes.items()},open('results/cross.json','w'),indent=1)
