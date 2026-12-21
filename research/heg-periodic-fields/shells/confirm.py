"""Transport an unchanged fit between two independent importance-sampling banks."""
from solve import *
def compare(train,test):
    z=json.load(open(dest/(train+'.json')))
    f,c,q,e,wt=unpack(test);h=e.shape;e=e.ravel();f-=z['mu']
    # Remove the reference amplitude only when the walks include the compact factor.
    base=np.zeros(f.shape[1]);shift=0.
    if test=='compact74':
        r=json.load(open('order/data/compact.json'))
        base[:2]=r['weight'];shift=base[:2]@(np.array(z['mu'][:2])-r['mu'])
    W0,p0=gate(f@base+shift,'poly')
    def tab(w,t):return np.stack([w,w*t],1).reshape(*h,2)
    ref=tab(wt,e);results={};tabs={}
    def evaluate(key,u,l):
        W,p=gate(f@u,l)
        a=p[:,None]*u-p0[:,None]*base
        T=e+2*(a*c).sum(1)+((q@a[:,:,None])[:,:,0]*a).sum(1)
        W*=wt/W0
        t=tab(W,T);tabs[key]=t
        results[key]=dict(gain=diff(ref,t),ess=W.mean()**2/(W*W).mean(),peak=W.max()/W.mean(),
            time=[diff(x,y) for x,y in zip(np.split(ref,2,1),np.split(t,2,1))],
            starts=[diff(ref[i::2],t[i::2]) for i in range(2)])
    for key in ['oldboth','oldfive','oldspin','olds2','oldmix','oldpair','oldp','tightboth','both','geom','all','fixedpoly','twoSpin','fourSpin','spectator','pairOnly','dipoles','quadrupoles','pairDipole','signedQuad']:
        if key not in z['model']:continue
        model=z['model'][key];u=base*0;u[model['ids']]=model['coef']
        for l in ['poly','asinh','fifth','exp']:
            evaluate(key+'_'+l,u,l)
    if test=='compact74':assert abs(results['fixedpoly_poly']['gain'][0])<1.e-8
    for key in tabs:results[key]['overTwo']=diff(tabs['oldboth_fifth'],tabs[key])
    for key in tabs:
        results[key]['overGeom']=diff(tabs['geom_fifth'],tabs[key])
        results[key]['toAll']=diff(tabs[key],tabs['all_fifth'])
    out=dest/('confirm'+test+'.json')
    out.write_text(json.dumps(results,indent=1))
    print(test,[(k,np.round(v['gain'],4).tolist()) for k,v in results.items() if k.endswith('fifth')],flush=True)
if __name__=='__main__':
    compare('direct74','compact74')
    compare('qdraw','tcsQ')
