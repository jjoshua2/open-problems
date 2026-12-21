import sys
sys.path.insert(0,'cycles')
from iterate import *
def run(item):
    g,v,c=start(item)
    p=dict(np.load(out/(item+'-1.npz')))
    x=np.load(cache/('walk'+item+'-1.npz'))['x']
    h=x.shape[:2]
    e,kin,sg,l,G,_=details(g,x,p['field'],p['node'])
    k=5e5/g.n/g.r**2
    z=amplitude(g,x,p['field'])
    def field(b):return calc(g,x,b) if g.d==3 else layer(g,b,6,x)
    F=field(p['field'])
    ans={}
    for key in ['1.0solve','0.5solve']:
        vec=np.load(cache/('direct'+item+'.npz'))[key]
        d=field(c+vec[23:])-F
        q=dets(g,x,v+vec[:23],dress)[:,0]
        wt=np.exp(2*(q[:,0]+z[:,0]+d[:,0]-l))
        E=z[:,4]*1e6/g.n/g.r-k*(z[:,2]+q[:,2]+((z[:,6:]+q[:,3:])**2).sum(1)-(d[:,2:]**2).sum(1))
        gain=pair(np.stack([np.ones_like(e),e],1).reshape(*h,2),np.stack([wt,wt*E],1).reshape(*h,2))
        ans[key]=dict(gain=gain,ess=wt.mean()**2/(wt@wt/len(wt)),peak=wt.max()/wt.mean())
    print(item,ans,flush=True)
    Path('melt/data/check'+item+'.json').write_text(json.dumps(ans,indent=1))
if __name__=='__main__':
    for i in sys.argv[1:]:run(i)
