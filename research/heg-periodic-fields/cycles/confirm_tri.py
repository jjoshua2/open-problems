from triangle import features
from iterate import *
import grok
def check():
    item='14_30';tag=item+'-2';seed=5714030
    g,v,c=start(item);p=dict(np.load(out/(tag+'.npz')))
    x,t,fn=drawnew(g,p['node'],p['field'],seed,48,2048)
    print('drawn',t,flush=True)
    h=x.shape[:2]
    e,kin,_,l,_,_=details(g,x,p['field'],p['node'])
    z=amplitude(g,x,p['field']);k=5e5/g.n/g.r**2
    q=dets(g,x,v,dress)[:,0]
    d=calc(g,x,c)-calc(g,x,p['field'])
    wt=np.exp(2*(q[:,0]+z[:,0]+d[:,0]-l))
    E=z[:,4]*1e6/g.n/g.r-k*(z[:,2]+q[:,2]+((z[:,6:]+q[:,3:])**2).sum(1)-(d[:,2:]**2).sum(1))
    def tab(w,y):return np.stack([w,w*y],1).reshape(*h,2)
    ref=tab(np.ones_like(e),e);pr=tab(wt,E)
    fit=json.load(open(out/'data'/('triangle'+tag+'.json')))['fits']['both']
    vals=[]
    for b in chunks(x,192):
        F=features(g,b)[0].transpose(0,2,1)@fit['w']
        F[:,0]+=fit['offset']
        A=raw(g,b).transpose(0,2,1)@p['field'][:-1]
        A[:,0]+=p['field'][-1]
        def capped(m):
            a,b=limit(m[:,0],6)
            return np.column_stack([a,b[:,None]*m[:,1:]])
        vals.append(capped(A+F)-capped(A))
    D=np.vstack(vals);w=np.exp(2*D[:,0])
    tri=tab(w,e+k*(D[:,1:]**2).sum(1))
    Q=dict(np.load(out/('tri-'+tag+'.npz')))
    f=grok.make(instance(g))
    err=max(abs(np.array([f(Q,g.r*a)[1] for a in x[:,0]])-(l+D[:,0]).reshape(h)[:,0]))
    assert err<1e-6
    a=dict(seed=seed,err=err,local=descr(e.reshape(h)),logrh=rh(l.reshape(h)),gap=se((e-kin).reshape(h)),vsPR=pair(pr,ref),extra=pair(ref,tri),triVsPR=pair(pr,tri),ess=[b.mean()**2/(b*b).mean() for b in (w,wt)])
    print(a,flush=True)
    (out/'data'/'tri_check.json').write_text(json.dumps(a,indent=1))
if __name__=='__main__':check()
