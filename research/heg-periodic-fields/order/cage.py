from ring import *
from itertools import product
def mapping():
    codes=np.arange(64)
    v=(codes[:,None]>>np.arange(6))&1
    p=v.sum(1)
    def pairs(g):
        return (v*np.roll(v,g,axis=1)).sum(1)/(2 if g==3 else 1)
    a=pairs(1);o=pairs(3)
    return a,o,p
a,o,p=mapping()
def compute_stats(tab):
    t=tab/np.sum(tab,axis=1,keepdims=True)
    def model(count):
        z=t[:,p==count]
        return z/z.sum(1,keepdims=True)
    q=model(2)
    A,B,S=[q[:,cond[p==2]].sum(1) for cond in [a==1,(a==0)&(o==0),o==1]]
    x=A/B;y=2*S/B
    ans=dict(x=x,y=y,penalty12=-np.log(x)/4,penalty32=-np.log(y)/4)
    for j in [3,4]:
        prob=model(j)
        guess=x[:,None]**a[p==j]*y[:,None]**o[p==j]
        guess/=guess.sum(1,keepdims=True)
        out={}
        if j==3:classes={'alternate':a==0,'mixed':a==1,'cluster':a==2}
        else:classes={'adj4':a==3,'bent4':(a==2)&(o==1),'straight4':o==2}
        for k,u in classes.items():
            obs=prob[:,u[p==j]].sum(1);pred=guess[:,u[p==j]].sum(1)
            out[k]=obs;ans[k]=obs;ans[k+'_pred']=pred;ans[k+'_delta']=obs-pred
        if j==3:
            ans['x3']=np.sqrt(out['cluster']/3/out['alternate'])
            ans['y3']=out['mixed']/(6*out['alternate']*ans['x3'])
        else:ans.update(x4=out['adj4']/out['bent4'],y4=2*out['straight4']/out['bent4'])
        ans['dx'+str(j)]=ans['x'+str(j)]-x;ans['dy'+str(j)]=ans['y'+str(j)]-y
        np.testing.assert_allclose(sum(out.values()),1)
    return ans
def run1(tag):
    y=loadcoords(tag);mat=compute(y[:,:,7:])
    counts=mat[:,:,30:].sum(1)
    total=counts.sum(0)
    stats=pack(compute_stats(np.vstack([total,total-counts])))
    print(tag,[(k,np.round(stats[k],4)) for k in ['x','y','x3','y3','x4','y4','alternate_delta','straight4_delta']],flush=True)
    (root/('cage'+tag+'.json')).write_text(json.dumps(dict(results=stats,frequencies=(total/total.sum()).tolist()),indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:run1(tag)
