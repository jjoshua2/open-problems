"""Frozen donor shape vs one, two and four target amplitudes."""
from shells import *
from scipy.optimize import minimize_scalar
def pack(g,y,B):
    t=np.concatenate([features2(g,a[:,7:]).transpose(0,2,1)@B for a in chunks(y,128)])
    v=t[:,1:]
    return t[:,0],v.transpose(0,2,1)@v*(5e5/g.n/g.r**2),y[:,:,5].flatten()
def run(src,item):
    g,y=dataset(item)
    def joint(k):return np.array(json.load(open(root/f'checks/shells_{k}.json'))['coeff']['joint'])
    c=joint(src)[:-1]
    t=joint(item)
    ratio=g.r/int(src.split('_')[1])
    group=np.array([0 if i%8<2 else 1 if i%8<5 else 2 for i in range(32)]+[3]*8)
    basis=c[:,None]*(group[:,None]==np.arange(4))
    B=np.column_stack([basis,t[:-1]])
    data=pack(g,y[:12],B)
    mu=data[0].mean(0)
    out={'fixed':np.r_[np.ones(4),0.]}
    if ratio!=1:
        for name,p in [('sqrt',.5),('linear',1.),('sixfifths',1.2),('fourthirds',4/3)]:
            out[name]=ratio**p*out['fixed']
    for name,A in [('one',np.ones((4,1))),('two',np.eye(2)[[0,0,0,1]]),('four',np.eye(4))]:
        a=fit(data,basis=np.vstack([A,np.zeros(A.shape[1])]))[0]
        out[name]=a[:-1]
    out['target']=np.eye(5)[-1]
    D=np.stack(list(out.values()),1)
    yy=np.load(f'../banks/bigcheck{item}.npy')
    f,Q,e=pack(g,yy,B)
    v=(f-mu)@D
    assert abs(-mu[-1]-t[-1])<1e-7
    h=1+(v/1.5)**6
    z=np.stack([v*h**(-1/6),((Q@D)*D).sum(1)*h**(-7/3)],2).reshape(*yy.shape[:2],-1,2)
    ans=stats(g,yy,np.concatenate([np.zeros_like(z[:,:,:1]),z],2),['base']+list(out))
    ans['amplitudes']={k:v.tolist() for k,v in out.items()}
    ans['coeff']={k:np.r_[B@v,-mu@v].tolist() for k,v in out.items()}
    if ratio!=1:
        # Retrospective conditional power optimum and delete-chain sensitivity.
        l=(f-mu)[:,:4].sum(1)
        q=Q[:,:4,:4].sum((1,2))
        def cost(p,i):
            a=ratio**p
            h=1+(a*l/1.5)**6
            w=np.exp(2*a*l*h**(-1/6))
            w.reshape(len(yy),-1)[i:i+1]=0.
            return w@(e+q*a*a*h**(-7/3))/w.sum()
        vals=np.array([minimize_scalar(cost,bounds=(-1,2),method='bounded',args=(i,)).x for i in range(len(yy)+1)])
        ans['test_power']=[vals[-1],vals[:-1].std()*np.sqrt(len(yy)-1)]
        ans['fit_power']=np.log(out['one'][0])/np.log(ratio)
    print(src,item,np.round(out['four'],3),np.round(ans['all_energy'],2),ans.get('fit_power'),ans.get('test_power'),flush=True)
    json.dump(ans,open(root/f'checks/transfer_{src}_to_{item}.json','w'),indent=1)
if __name__=='__main__':
    for src,dst in [('74_10','74_20'),('74_10','114_10'),('37_10','57_10'),('37_10','113_10')]:run(src,dst)
