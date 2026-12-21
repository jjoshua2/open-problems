"""Minimum added Dirichlet cost for a prescribed change of conditional spin gap."""
from solve import *
from exterior import probabilities
def local(tag):
    x=coords(tag)[0]
    f,c,q,e,wt=unpack(tag)
    mat=np.vstack([probabilities(t)[0] for t in np.array_split(x.reshape(len(x),-1,2),160)])
    return f,c,q,e,mat[:,:,0],mat[:,:,1]-mat[:,:,2]
def train():
    f,c,q,e,n,r=local('compact74')
    prior=json.load(open('order/data/compact.json'))
    model=json.load(open(dest/'draw.json'))
    W=gate((f-model['mu'])@model['weight'],'fifth')[0]/gate((f[:,:2]-prior['mu'])@prior['weight'],'poly')[0]
    W/=W.sum();mu=W@f
    ids=[j for j in range(26) if j%13 not in (9,12)]
    mean=(W@r)/(W@n)
    L=2*(W[:,None]*(r-mean*n)/(W@n))@[-1.,1.]
    g=L@f
    G=np.einsum('b,bij->ij',W,q)
    z=np.zeros(26);z[ids]=np.linalg.solve(G[ids][:,ids],g[ids])
    return dict(center=mu.tolist(),slope=(z/(g@z)).tolist(),rho=g@z,
                baseline=mean[1]-mean[0],change=.008,predictedCost=.008**2/(g@z))
def test(model,tag):
    f,c,q,e,n,r=local(tag);h=e.shape
    z=np.array(model['slope']);x=(f-(model['center'] if tag=='star74' else f.mean(0)))@z;a=c@z;b=np.einsum('i,bij,j->b',z,q,z)
    def gap(t):
        W,p=gate(t*x,'fifth');E=e.ravel()+2*t*p*a+t*t*p*p*b
        v=np.column_stack([W,W*E,n*W[:,None],r*W[:,None]]).reshape(*h,6)
        def stat(v):
            y=v.sum(1);u=np.vstack([y.sum(0),y.sum(0)-y])
            return u[:,1]/u[:,0],(u[:,4:]/u[:,2:4])@[-1.,1.]
        energy,score=stat(v)
        return energy,score,v,dict(ess=W.mean()**2/(W@W/len(W)),peak=W.max()/W.mean(),energy=jk(energy),residual=jk(score),
                       split=[jk(stat(tab)[1]) for tab in np.split(v,2,axis=1)])
    base,contrast,_,zero=gap(0.)
    ans=dict(training=model,zero=zero)
    for prefix,t in [('full',model['change']),('half',model['change']/2)]:
        ip,sp,_,plus=gap(t)
        im,sm,_,minus=gap(-t)
        for cost,s,y in [(ip,sp,plus),(im,sm,minus)]:
            y.update(cost=jk(cost-base),shift=jk(s-contrast))
        ans[prefix]=dict(plus=plus,minus=minus,even=jk(.5*(ip+im)-base),
                         odd=jk(.5*(ip-im)),response=jk(.5*(sp-sm)))
        print(tag,prefix,'cost',plus['cost'],minus['cost'],'residual',plus['residual'],minus['residual'],flush=True)
    (dest/('tilt'+tag+'.json')).write_text(json.dumps(ans,indent=1))
if __name__=='__main__':
    direction=train()
    print(direction['predictedCost'],direction['baseline'],flush=True)
    (dest/'direction.json').write_text(json.dumps(direction,indent=1))
    for tag in sys.argv[1:]:test(direction,tag)
