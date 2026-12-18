"""Larger independent uniform stress panel for the joint states at c = .85."""
from targets import *
def run(g):
    item=f'{g.n}_{g.r}'
    c=np.array(json.load(open(root/f'checks/shells_{item}.json'))['coeff']['joint'])
    x=np.random.default_rng(394011).uniform(-g.L/2,g.L/2,(2048,g.n*g.d))
    def logs(x):
        y=draw(g,c,2,x=x)[:,0]
        return np.column_stack([g.draw(x=x)[:,0],y])
    a=2*(logs(.85*x)-logs(x))+g.n*g.d*np.log(.85)
    ans=dict(n=len(x),labels=['base','joint'],positive=(a>0).sum(0).tolist(),worst=a.max(0).tolist(),
             added=int(((a[:,0]<=0)&(a[:,1]>0)).sum()),removed=int(((a[:,0]>0)&(a[:,1]<=0)).sum()))
    print(item,ans,flush=True)
    return ans
if __name__=='__main__':
    out={f'{n}_{r}':run(Large(n,r)) for n,r in paths}
    json.dump(out,open(root/'checks/probes.json','w'),indent=1)
