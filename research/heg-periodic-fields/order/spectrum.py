"""Project distinct site-pair correlations onto a few square reciprocal orbits."""
from spatial import *
from itertools import product
so=ct.CDLL('./order/libspec.so')
so.spatial.argtypes=lib.spatial.argtypes;so.spatial.restype=None
def run(tag):
    y=loadcoords(tag);n=(y.shape[2]-7)//2
    X=np.ascontiguousarray(y[:,:,7:]);z=np.empty((*y.shape[:2],3*(len(cols)+12)+3))
    so.spatial(n,X.size//(2*n),X.ctypes.data,z.ctypes.data)
    r={}
    for j,m in enumerate(['c','s','h']):
        t=z[:,:,j*(len(cols)+12):(j+1)*(len(cols)+12)]
        power=t[:,:,len(cols):]
        raw=power[:,:,0::2]
        dis=power[:,:,1::2]
        np.testing.assert_allclose(dis[:,:,0],t[:,:,4],atol=1e-9)
        np.testing.assert_allclose(raw[:,:,0],t[:,:,1]-t[:,:,0],atol=1e-9)
        r[m]=dict(dis=stats(dis).tolist(),total=stats(raw+t[:,:,:1]).tolist(),difference=stats(dis-dis[:,:,:1]).tolist(),fullDiff=stats(raw-raw[:,:,:1]).tolist())
    print(tag,'spin',np.round(r['s']['difference'][1],5),'hex',np.round(r['h']['difference'][1],5),flush=True)
    (root/('spec'+tag+'.json')).write_text(json.dumps(r,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:run(tag)
