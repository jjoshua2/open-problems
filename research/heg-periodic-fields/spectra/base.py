"""All runs start from the published joint/ states. Do not overwrite earlier banks."""
from direct import *
from bridge2 import combine
outdir=Path("spectra/data")
def save(tag,obj):
    text=json.dumps(obj,allow_nan=False,indent=1,default=lambda x:x.tolist())
    (outdir/(tag+'.json')).write_text(text+'\n')
def readout(tag):return json.loads((outdir/(tag+'.json')).read_text())
def draw(m,p,key,seed,spec):
    t=time.time();y=m.draw(p,seed,*spec);a=desc(y)
    l,s,e=m.evalenergy(p,y[:2,:12])
    np.testing.assert_allclose(l,y[:2,:12,0],rtol=0,atol=1e-7)
    np.testing.assert_allclose(e,y[:2,:12,5],rtol=0,atol=1e-5)
    np.save(cache/key,y);meta=dict(spec=spec,seed=seed,stats=a,params=p.tolist())
    print(key,a['E'],'checks',np.round([a['time'],a['groups'],a['balance'][0]/a['balance'][1]],2),round(time.time()-t,2),flush=True)
    save(key,meta);return y
def compare2(m,p,q,a,b):
    # Compare q against p. Use mixture-normalized ratios that tolerate nodal changes.
    u,s,e=m.evalenergy(q,a);v,t,f=m.evalenergy(p,b)
    rows=[(u-a[:,:,0],s*a[:,:,1],a[:,:,5],e),(b[:,:,0]-v,t*b[:,:,1],f,b[:,:,5])]
    return combine(rows)
def flow():
    m,p,m.lib=setup('B90');q=p.copy();q[-1]=-.50
    for j in range(2):
        y=draw(m,q,'combo'+str(j),151000000+1000*j,[16,768,3200,6])
        z=bank('directB90') if j==0 else draw(m,p,'refB90',151002000,[16,768,3200,6])
        res=compare2(m,p,q,z[:,::2],y[:,::2]);save('comboGain'+str(j),res)
        print(res['vsAlt'],flush=True)
if __name__=='__main__':flow()
