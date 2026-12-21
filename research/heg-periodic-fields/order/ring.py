from spatial import *
import math
so=ct.CDLL('./order/libring.so')
so.ring.argtypes=lib.spatial.argtypes;so.ring.restype=None
def compute(x):
    x=np.ascontiguousarray(x)
    n=x.shape[-1]//2
    z=np.empty((*x.shape[:-1],94))
    so.ring(n,x.size//(2*n),x.ctypes.data,z.ctypes.data)
    return z
def obs(z):
    r={str(i):z[i] for i in range(7)}
    r.update(violations=z[7],S2=z[8],C2=z[9],locking=z[10],hex=z[11],adj=z[13]/z[2],bent=z[14]/z[2],straight=z[15]/z[2],nonadj=z[15]/(z[14]+z[15]),stripe=z[15],hexStraight=z[18]/z[12],looseStraight=(z[15]-z[18])/(z[2]-z[12]),isolatedStraight=z[21]/z[23],hexPower=z[24]/36,excess=z[25],onsite=z[26],offsite=z[27],far=z[28],farcount=z[29])
    if np.all(z[29]>0):r['farCos']=z[28]/z[29]
    return r
def estimate(mat,w):
    A=np.column_stack([(mat*w[:,:,None]).sum(1),w.sum(1)])
    T=np.vstack([A.sum(0),A.sum(0)-A])
    z=T[:,:-1]/T[:,[-1]]
    return obs(z.T)
def pack(v):
    return {k:[a[0],a[1:].std()*np.sqrt(len(a)-2)] for k,a in v.items()}
def run(tag):
    y=loadcoords(tag);n=(y.shape[2]-7)//2
    mat=compute(y[:,:,7:]);one=np.ones(y.shape[:2])
    np.testing.assert_allclose(mat[:,:,2],mat[:,:,13:16].sum(2))
    a=dict(n=n,means=pack(estimate(mat,one)))
    if tag in ['hold74_30','direct74']:
        params=json.load(open('melt/data/frozen.json'))
        # Obtain order features without resampling.
        ret=calc(y[:,:,7:])
        X=np.stack([36*ret[m+'_onsite'] for m in 'csh'],2)
        v=(X-np.array(params['mu'])[::2][:3])@np.array(params['models']['local'])[::2][:3]
        w=1+2*v+2*v*v
        right,left=(one,1/w) if tag=='direct74' else (w,one)
        p=estimate(mat,right);q=estimate(mat,left)
        a['diff']=pack({k:p[k]-q[k] for k in p})
    print(tag,[(k,np.round(a['means'][k],4)) for k in ['2','adj','bent','straight','nonadj','hexStraight','excess','locking','offsite','far']],flush=True)
    (root/('ring'+tag+'.json')).write_text(json.dumps(a,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:run(tag)
