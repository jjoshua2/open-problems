"""New square reference chains after selecting the matched high-frequency band."""
from bands import *
def check2(item):
    g,c,o,s=init(item)
    assert g.n==74
    seed=674000+g.r*100
    y=draw(g,c,o,seed=seed,burn=1200,chains=24,thin=4,count=768)
    print(item,'drawn',flush=True)
    x=y[:,:,7:];H=x.shape[:2]
    z=layer(g,c,o,x)
    base=g.draw(x=x)
    K=5e5/g.r**2/g.n
    G=base[:,6:]+z[:,2:]
    e=base[:,5]-K*(z[:,1]+((base[:,6:]+G)*z[:,2:]).sum(1))
    gap=e-1e6/g.n/g.r*base[:,4]-K*(G*G).sum(1)
    y[:,:,5]=e.reshape(H)
    v=np.array(json.load(open(dest/f'bands{item}.json'))['models']['high'])
    arms=[]
    for a in chunks(x,256):
        f=fields2(g,a)
        v0=v.copy();v0[8:16]=0
        h=np.stack([contract(f,p,1.5) for p in [v0,v]],1)
        arms.append(np.stack([h[:,:,0],K*(h[:,:,1:]**2).sum(2)],2))
    d=np.vstack(arms).reshape(*H,2,2)
    result=stats(g,y,np.concatenate([0*d[:,:,:1],d],2),['current','no_spin','high'])
    result.update(seed=seed,kinetic_gap=se(gap.reshape(H)),local=descr(e.reshape(H)),log_rhat=rh(y[:,:,0]))
    record('check'+item,result)
    print(item,result['by_trial'],result['kinetic_gap'],result['log_rhat'],flush=True)
if __name__=='__main__':
    for item in sys.argv[1:]:check2(item)
