"""A prediction on three new sizes and a pair-distance decomposition."""
from transport import *
from functools import lru_cache
from analyze import split_z
lib=ct.CDLL('./stiffness/bands_native.so')
lib.split.argtypes=[ct.c_int]*3+[ct.c_void_p]*3
lib.split.restype=None
H=1024
@lru_cache(maxsize=1)
def model(n):
    v=np.mgrid[-15:16,-15:16].reshape(2,-1).T
    norm=(v*v).sum(1);q=np.sqrt(norm*4*np.pi/n)
    inner=(q>=1)&(q<1.8);outer=(q>=2.5)&(q<3.3)
    w=inner/inner.sum()-outer/outer.sum()
    a=np.zeros((H,H));a[tuple(v.T)]=w
    tab=np.ascontiguousarray(np.pad(np.fft.fft2(a).real,((1,3),(1,3)),mode='wrap'))
    co=np.bincount(norm,weights=w)[:226]
    weights=co/np.maximum(1.,np.bincount(norm)[:226]/2)
    return tab,weights,float(co[ix]@free(n)),[int(inner.sum()),int(outer.sum())]
def measure(tag):
    x,n,r,e,_=bank(tag);assert n<=116
    x=np.ascontiguousarray(x);tab,w,s0,counts=model(n)
    y=np.empty((len(x),8));s=np.empty((len(x),454));p=kernel(n)
    lib.split(n,len(x),H,x.ctypes.data,tab.ctypes.data,y.ctypes.data)
    native.measure(n,len(x),x.ctypes.data,p.ctypes.data,s.ctypes.data)
    same=y[:,:4];opp=y[:,4:];d=same-opp
    direct=s[:,2::2]@w;charge=s[:,3::2]@w
    err=max(np.max(abs(d.sum(1)-direct)),np.max(abs((same+opp).sum(1)-charge)))
    assert err<1e-5,err
    x=direct.reshape(e.shape)
    a=np.column_stack([direct,charge,d,np.cumsum(d,1)[:,:3],same,opp,s[:,4]/2])
    v=leave(a.reshape(*e.shape,-1).mean(1))
    names=['spin','charge','r0','r1','r2','r3','below275','below4','below6','same0','same1','same2','same3','opp0','opp1','opp2','opp3','fundamental']
    ans=dict(zip(names,estimates(v)));ans.update(error=err,free=s0,counts=counts,checks=split_z(x))
    print(tag, np.round(ans['spin'],4),np.round([ans[k][0] for k in names[2:6]],4),round(err,9),flush=True)
    return ans
def delta(a,b):
    return {k:[a[k][0]-b[k][0],np.hypot(a[k][1],b[k][1])] for k in a if k not in ('free','error','counts','checks')}
def run(tags):
    D={t:measure(t) for t in tags}
    changes={}
    for n in [26,58,74,90,98,114]:
        prefix='bare%d_'%n
        if prefix+'40' in D and prefix+'20' in D:
            changes[n]=delta(D[prefix+'40'],D[prefix+'20'])
    r0,r1=[D['bare74_'+str(r)]['spin'] for r in (20,40)]
    p=(np.sqrt(34)-np.sqrt(20))/(np.sqrt(40)-np.sqrt(20))
    prediction=dict(shift=changes[74]['spin'],mid=[(1-p)*r0[0]+p*r1[0],np.hypot((1-p)*r0[1],p*r1[1])])
    (out/'bands.json').write_text(json.dumps(dict(prediction=prediction,changes=changes,direct=D),indent=1))
if __name__=='__main__':run(sys.argv[1:])
