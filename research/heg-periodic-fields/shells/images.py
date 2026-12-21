"""Keep each physical neighbor vector, give periodic copies separate identities."""
from features import *
from itertools import product
from solve import jk

def quantities(x,d,w,wt,h):
    v=[]
    for j in range(0,len(x),48):
        a=feat(x[j:j+48],d,w)
        z=a[:,[0,1,9,12],1:]
        v.append(z@z.transpose(0,2,1))
    q=np.concatenate(v)
    m=(q*wt[:,None,None]).reshape(*h,4,4).sum(1)
    a=np.concatenate([m.sum(0)[None],m.sum(0)[None]-m])
    b=-a[:,0,1]/a[:,0,0]
    return dict(beta=jk(b),R2=jk(b*b*a[:,0,0]/a[:,1,1]),
                scalar=jk(a[:,0,3]/a[:,0,0]),vector=jk(a[:,0,2]/a[:,0,0]),
                imbalance=jk(b-a[:,0,2]/a[:,0,0]))
def run(tag):
    x,e,wt,_,rs,d=coords(tag)
    h0=(len(e)//2,64);sel=np.arange(e.size).reshape(e.shape)[:h0[0],:h0[1]*8:8].ravel()
    x=x[sel];wt=wt[sel]
    n=x.shape[1]//d
    L=(4*np.pi*n/3)**(1/3)
    shifts=L*np.array(list(product(range(2),repeat=d)))
    y=(x.reshape(-1,1,n,d)+shifts[None,:,None,:]).reshape(len(x),-1)
    ans={}
    for key,w in [('wide',old),('radiusOnly',(a3,3.3,1.)),('cutOnly',(a2,2.4,2.4-a2)),('tight',narrow(d)),('inside',(a3,1.93,1.93-a3))]:
        res={k:quantities(a,d,w,wt,h0) for k,a in [('grouped',x),('separate',y)]}
        print(tag,key,[(k,round(a['beta'][0],6),round(a['R2'][0],4)) for k,a in res.items()],flush=True)
        ans[key]=res
    assert abs(ans['inside']['grouped']['beta'][0]-ans['inside']['separate']['beta'][0])<1.e-11
    (dest/('images'+tag+'.json')).write_text(json.dumps(ans,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:run(tag)
