import ctypes as ct
import json,time,glob,sys,hashlib
import numpy as np
from sample import load
from check import evaluate
from stable import smooth
from qrec_verify import hamiltonians as H, instance as I

def export(n):
    z,i,j,g,digest=load(n)
    inst=json.load(open(glob.glob(f'pyrochlore-*_{n}_P.json')[0]))
    l=H.spin_lattice(inst)
    K=np.zeros_like(z['K'])
    for a,b,_ in l['nn']:
        K[a,b]+=l['J1']
        K[b,a]+=l['J1']
    assert not l['nnn'] and np.array_equal(K,z['K'])
    w=np.array(json.load(open(f'fit{n}.json'))['coefficients']['extended'])
    host=f'state{n}.dat'
    with open(host,'wb') as f:
        np.array([n,len(i)],'<i4').tofile(f)
        np.array([z[k] for k in ('t','m','q','s','w','k')],'<f8').tofile(f)
        for a in [z['f'],i,j,g,w]:a.tofile(f)
    so=ct.CDLL('./host.so')
    assert so.qmbl_init(host.encode())==0
    ptr=ct.c_void_p
    so.logpsi.argtypes=[ptr,ct.c_int,ct.c_int,ptr,ptr]
    so.logpsi.restype=None
    def run(x):
        x=np.ascontiguousarray(x,np.int8)
        re,im=np.empty(len(x)),np.empty(len(x))
        so.logpsi(x.ctypes.data,len(x),n,re.ctypes.data,im.ctypes.data)
        return re+1j*im
    train=np.load('train%d.npz'%n)
    xs=train['xs'].reshape(-1,n)
    raw=train['xy'].reshape(-1,52)
    ix=np.unique(np.r_[np.linspace(0,len(xs)-1,192,dtype=int),
                 np.argsort(raw[:,50])[-32:],np.argsort(abs(raw[:,:25]@w))[:32]])
    x=xs[ix]
    ref=[]
    for row in x:
        sign,log,b,_=evaluate(z,i,j,g,row)
        F=b@w
        ref.append(log+np.log(abs(F))+1j*np.pi*(sign*F<0))
    ref=np.array(ref)
    native=ref
    ref=np.array([smooth(z,i,j,g,row,w) for row in x])
    other=np.array([smooth(z,i,j,g,row,w,1) for row in x])
    cross=np.max(abs(np.expm1(other-ref)))
    native_err=np.max(abs(np.expm1(native-ref)))
    assert cross<1.e-7
    y=run(x)
    assert np.array_equal(y,run(x[::-1])[::-1])
    assert np.array_equal(y,np.concatenate([run(t) for t in np.array_split(x,17)]))
    error=np.max(abs(np.expm1(y-ref)))
    assert error<1e-6, error
    np.savez_compressed(f'ref{n}.npz',x=x,logpsi=ref)
    wall,cpu=time.monotonic(),time.process_time()
    out=run(xs[:8192])
    wall,cpu=time.monotonic()-wall,time.process_time()-cpu
    assert np.isfinite(out).all()
    return dict(n=n,bonds=len(i),geometry=inst['instance_id'],old_row=I.record(inst)['energy']/I.per_site_divisor(inst),
                checkpoint=hashlib.sha256(open(host,'rb').read()).hexdigest(),reference_rows=len(ix),max_error=error,two_lines=cross,dense_vs_stable=native_err,
                repeat_and_permutation=True,cpu_per_row=cpu/len(out),wall8192=wall)
if __name__=='__main__':
    res=[export(n) for n in [96,108]]
    print(res)
    json.dump(res,open('export.json','w'),indent=1)
