"""Test whether a preferred axis from the half twist explains the distant signal."""
from texture import *
def connected(t):
    y=np.load(cache/(t+'.npy'),mmap_mode='r')[:,::3]
    s=System(2,30,'fluid')
    x=y[:,:,7:].reshape(-1,64,2)
    z=np.vstack([batch(x[i:i+48],s,oriented=True) for i in range(0,len(x),48)]).reshape(*y.shape[:2],-1)
    u,a,b,c,d,aa,ra=[leave(v.T) for v in z.T]
    v=(a*a+b*b)/u**2;w=(a*c+b*d)/u**2
    out={key:err(t0) for key,t0 in dict(raw=aa/u,adjusted=ra/u,meanProduct=v,adjustedProduct=w,connected=aa/u-v,connectedAdjusted=ra/u-w).items()}
    base=json.loads((dest/('texture'+t+'.json')).read_text())
    np.testing.assert_allclose(out['adjusted'],base['adjusted'])
    print(t,np.round(np.array(list(out.values()))*1e3,4).tolist(),flush=True)
    return out
if __name__=='__main__':
    table={}
    for tag in sys.argv[1:]:
        table[tag]=connected(tag)
        (dest/'connected.json').write_text(json.dumps(table,indent=1))
