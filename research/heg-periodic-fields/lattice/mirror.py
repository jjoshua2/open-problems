"""Two-determinant-product parity projections on the partially filled triangular shell."""
from bf2 import *
def measure(tag):
    s=System(2,int(tag.split('_')[1]),'fluid');r=s.r
    q=s.site.copy();init(s)
    if r<30:rec=json.load(open(dest/('lowerfluid64_'+str(r)+'.json')))[-1]
    else:
        rec=json.load(open(dest/(tag.removeprefix('rep')+'.json')))
        if 'steps' in rec:rec=rec['steps'][-1]
    p=np.array(rec['params'])
    data=np.load(cache/(tag+'.npy'),mmap_mode='r')
    x=data[:,:,7:].reshape(-1,s.n,2)
    n=s.recip[0]/np.linalg.norm(s.recip[0]);op=2*np.outer(n,n)-np.eye(2)
    # Reflection maps (i,j) to (i-j,-j), which leaves twist invariant.
    assert np.allclose(q[-1]@op,np.array([3.5,2])@s.recip)
    np.testing.assert_allclose(s.evaluate(p,x[:16])[0][:,0],data[0,:16,0],atol=1.e-7,rtol=0)
    check=s.evaluate(p,x[:16]@op)[0]
    s.site[30:32]=q[-1]@op
    a=s.evaluate(p,x)[0]
    np.testing.assert_allclose(a[:16,:3],check[:,:3],atol=1e-6,rtol=1.e-7)
    e=data[:,:,5];h=e.shape
    alt=data[:,:,4]-5e5/s.n/r**2*(a[:,1]+(a[:,3:]**2).sum(1)).reshape(h)
    dr=data[:,:,0]-a[:,0].reshape(h)
    c=data[:,:,1]*a[:,2].reshape(h)/np.cosh(dr)
    C=leave(c);H=leave(c*(e+alt)*.5);u=leave(e)
    ans=dict(overlap=err(C),coupling=err(H-u*C))
    for parity,key in [(1,'even'),(-1,'odd')]:
        w=1+parity*c
        v=(u+parity*H)/(1+parity*C)
        ans[key]=dict(energy=err(v),gain=err(u-v),ess=w.mean()**2/(w*w).mean())
    print(tag,np.round([*ans['overlap'],*ans['even']['gain'],*ans['odd']['gain']],4).tolist(),flush=True)
    return ans
if __name__=='__main__':
    table={}
    for t in sys.argv[1:]:
        table[t]=measure(t)
        (dest/'mirror.json').write_text(json.dumps(table,indent=1))
