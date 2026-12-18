"""Cross-dimensional transfer experiment. Uses target coordinates only for the projection."""
from direct import *
from train import compact
from scipy.optimize import minimize_scalar

def transfer(g,pilot):
    donor=source(26,20)[:-1]
    ids=[i for i in compact(g) if i%11<2]
    z=features(g,pilot[:,:128,7:])
    mu=z[:,:,0].mean(0)
    a=z[:,:,1:].transpose(0,2,1).reshape(-1,55)
    K=a.T@a
    v=donor.copy()
    v[ids]-=np.linalg.solve(K[np.ix_(ids,ids)],(K@donor)[ids])
    def centered(c):return np.r_[c,-mu@c]
    return centered(v),centered(donor)

def energy(y,stats,scale):
    x=np.tanh(stats[:,:,0]*scale)
    k=stats[:,:,1]*scale**2*(1-x*x)**2
    w=np.exp(2*x)
    return (w*(y[:,:,5]+k)).sum(1),w.sum(1)

def optimum(y,stats):
    def objective(t):
        num,den=energy(y,stats,t)
        return num.sum()/den.sum()
    return minimize_scalar(objective,bounds=(.05,2.5),method='bounded').x

def trial(r,develop=False):
    g=Gas(14,r)
    if develop:
        pilot=bank(g,21000)
        y=np.concatenate([bank(g,s)[:,1::4] for s in (31000,41000)])
    else:
        pilot=g.draw(seed=82000,count=128)
        y=g.draw(seed=83000,count=2048)
    v,m=transfer(g,pilot)
    models={'bridge':v*.5*(r/30)**1.2,'linear':v*.5*(r/30),'fourThirds':v*.5*(r/30)**(4/3),'raw':m,'unprojected_scaled':m*(r/60),'half':v*.5,'unit':v,'root':v*(r/60)**.5,'native':forecast(14,r)['primary'] if not develop else source(14,r)}
    stats=[]
    for a in chunks(y):
        t=features(g,a[:,7:]).transpose(0,2,1)@v[:-1]
        stats.append(np.stack([t[:,0]+v[-1],(t[:,1:]**2).sum(1)*5e5/g.n/g.r**2],1))
    stats=np.vstack(stats).reshape(*y.shape[:2],2)
    opt=optimum(y,stats)
    if develop:
        print(r,opt,flush=True)
        return
    D=compute(g,y,models)
    ans,z=assess(g,y,D)
    ans.update(optimum=opt,labels=['base','grok']+list(models),bridge=models['bridge'].tolist())
    x=y[:,::64,7:].reshape(-1,42)
    ans['equilibrium']=scan(g,models['bridge'],x)
    ans['random']=scan(g,models['bridge'],np.random.default_rng(8713).uniform(-g.L/2,g.L/2,(64,42)))
    ans['pass'] &= max(v['max'][1] for v in ans['random'].values())<0
    ans['derivative_errors']=diagnostic(g,models['bridge'],y)
    json.dump(ans,open(f'results/bridge{r}.json','w'),indent=1)
    print(r,opt,np.round(ans['all_energy'],2),ans['gain'],ans['se'],flush=True)
if __name__=='__main__':
    for r in ([30,60,80] if len(sys.argv)>1 else [40,70,90]):trial(r,len(sys.argv)>1)
