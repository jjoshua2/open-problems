from pathlib import Path
import ctypes as ct
import numpy as np
import json,sys
root=Path('order/data')
banks=Path('../banks')
lib=ct.CDLL('./order/libspatial.so')
lib.spatial.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p]
lib.spatial.restype=None
cols=['onsite','total','axis','fourth','distinct','lt33','33to45','45to66','gt66','annulus','count','count66']+['d'+str(j) for j in range(20)]+['raw'+str(j) for j in range(20)]
def calc(x):
    x=np.ascontiguousarray(x,dtype=float)
    n=x.shape[-1]//2
    z=np.zeros((*x.shape[:-1],3*len(cols)+3))
    lib.spatial(n,x.size//(2*n),x.ctypes.data,z.ctypes.data)
    ret={m+'_'+key:z[...,i*len(cols)+j] for i,m in enumerate(['c','s','h']) for j,key in enumerate(cols)}
    for i,m in enumerate(['cs','sh','hc']):ret[m]=z[...,3*len(cols)+i]
    for m in ['c','s','h']:
        R=lambda key:ret[m+'_'+key]
        ret[m+'_overlap']=R('total')-R('distinct')
        ret[m+'_near']=R('total')-R('gt66')
        ret[m+'_far45']=R('gt66')+R('45to66')
        ret[m+'_offsite']=R('total')-R('onsite')
        ret[m+'_adjacent']=R('overlap')-R('onsite')
        np.testing.assert_allclose(sum(R('raw'+str(j)) for j in range(20)),R('total')-R('onsite'),atol=1.e-10)
        np.testing.assert_allclose(sum(R('d'+str(j)) for j in range(20)),R('distinct'),atol=1e-10)
    for key in ['distinct','lt33','33to45','45to66','gt66','annulus','far45']:
        ret['sNull_'+key]=ret['s_'+key]-(3/((n-1)*(n-3)))*ret['c_'+key]
    return ret
def stats(mat):
    c=mat.mean(1)
    return np.array([c.mean(0),c.std(0,ddof=1)/np.sqrt(len(c))]).T
def jack(a,w):
    v=np.column_stack([(a*w[:,:,None]).sum(1),w.sum(1)])
    def rat(z):return z[...,:-1]/z[...,[-1]]
    return rat(v.sum(0)),rat(v.sum(0)-v)
def contrast(a,w1,w0):
    r,s=jack(a,w1);p,q=jack(a,w0)
    return np.stack([r-p,(s-q).std(0)*np.sqrt(len(a)-1)],1)
def loadcoords(tag):
    if tag=='fresh26':return np.pad(np.load(banks/'fresh26.npz')['x'],((0,0),(0,0),(7,0)))
    return np.load(banks/(tag+'.npy'))
def run(tag):
    y=loadcoords(tag);n=(y.shape[2]-7)//2
    ret=calc(y[:,:,7:])
    if tag.startswith('panel'):prior='bonds'+tag[5:];ref=json.load(open('melt/data/'+prior+'.json'))
    else:ref=None
    if ref:
        for k,j in [('h_total','sixGlobal'),('h_distinct','sixDistinct')]:
            np.testing.assert_allclose(stats(ret[k])/n,ref[j]['energy'],atol=1e-10)
    mat=np.stack(list(ret.values()),2)
    def table(z):return dict(zip(ret,z.tolist()))
    summary=table(stats(mat))
    a=dict(n=n,shape=list(y.shape[:2]),means=summary)
    if tag in ['hold74_30','direct74','panel74_30']:
        params=json.load(open('melt/data/frozen.json'))
        X=np.stack([36*ret[m+'_onsite'] for m in 'csh'],2)
        v=(X-np.array(params['mu'])[::2][:3])@np.array(params['models']['local'])[::2][:3]
        w=1+2*v+2*v*v
        reverse=tag=='direct74'
        one=np.ones_like(w)
        w1,w0=(one,1/w) if reverse else (w,one)
        a['diff']=table(contrast(mat,w1,w0))
        delta=table(contrast(mat[:,:len(w[0])//2],w1[:,:len(w[0])//2],w0[:,:len(w[0])//2]))
        a['first']=delta
        a['second']=table(contrast(mat[:,len(w[0])//2:],w1[:,len(w[0])//2:],w0[:,len(w[0])//2:]))
    print(tag,[(k,np.round(summary['h_'+k],5)) for k in ['total','overlap','distinct','lt33','33to45','45to66','gt66']],flush=True)
    (root/(tag+'.json')).write_text(json.dumps(a,indent=1))
if __name__=='__main__':
    for t in sys.argv[1:]:run(t)
