"""Remove the target pair tangent in the kinetic metric without using target energies."""
from between import *
from train import compact

def run(item,others):
 g=Gas(*map(int,item.split('_')))
 # 4096 unlabeled pilot frames
 K=np.zeros((55,55));mu=np.zeros(55)
 for a in chunks(bank(g,21000)[:,:128]):
    h=features(g,a[:,7:])
    mu+=h[:,:,0].sum(0)/4096
    G=h[:,:,1:].transpose(0,2,1).reshape(-1,55)
    K+=G.T@G/4096
 ids=[i for i in compact(g) if i%11<2]
 models={};p={}
 for key in others:
    n,r=map(int,key.split('_'));m=source(n,r)[:-1].copy()
    P=np.zeros(55)
    P[ids]=np.linalg.solve(K[np.ix_(ids,ids)],(K@m)[ids])
    p[key]=float(P@K@P/(m@K@m))
    for name,c in [('raw',m),('project',m-P),('pair',P),('half',.5*(m-P)),('vector',m*(np.arange(55)%11>=2))]:
        models[key+'_'+name]=np.r_[c,-c@mu]
 y=np.concatenate([bank(g,s)[:,1::4] for s in (31000,41000)])
 C=np.stack(list(models.values()),axis=1)
 ans=[]
 for a in chunks(y):
    z=features(g,a[:,7:])
    t=(z.transpose(0,2,1)@C[:-1]).transpose(0,2,1)
    t[:,:,0]=np.tanh(t[:,:,0]+C[-1]);t[:,:,1:]*=1-t[:,:,:1]**2
    ans.append(np.stack([t[:,:,0],np.sum(t[:,:,1:]**2,2)*5e5/g.n/g.r**2],2))
 d=np.concatenate(ans).reshape(*y.shape[:2],-1,2)
 out={}
 for i,k in enumerate(models):
    a,z=assess(g,y,np.concatenate([np.zeros_like(d[:,:,:1])]*2+[d[:,:,i:i+1]],axis=2))
    out[k]=dict(gain=a['gain'][0],se=a['se'][0],ess=a['weights_ess'][2],start=a['start_z'][0],time=a['time_z'][0])
 print(item,p,[(k,round(v['gain'],2),round(v['se'],2)) for k,v in out.items()],flush=True)
 return dict(fraction=p,measures=out)
if __name__=='__main__':
 routes={'14_30':['26_20','42_20'],'14_60':['26_20'],'14_80':['26_20'],'26_20':['14_30','42_20'],'42_20':['14_30','26_20']}
 json.dump({i:run(i,q) for i,q in routes.items()},open('results/projection.json','w'),indent=1)
