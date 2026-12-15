# SPDX-License-Identifier: Apache-2.0
"""Spin-spin-charge responses in the physical coordinates of the 18-step state."""
from cache_signed import root,trainids,test,earlier
from flow_fit import fields, select, keys, np, CDLL, c_int, c_void_p, gram, coulomb, DEN, potential, ProcessPoolExecutor
def choose():
    m=np.load('moments.npz')
    rank=abs(m['force']/m['sem'])
    pool=[i for i,k in enumerate(keys) if len(k)==3 and k[-1][0]]
    return np.array(sorted(pool,key=lambda i:-rank[i])[:12])
idx=choose()
K,signs,abc,starts,sizes=select(idx)
K=np.ascontiguousarray(K)
signs=np.ascontiguousarray(signs)
assert len(K)<=256 and abc.min()>=0 and abc.max()<len(K)
fn=CDLL(str((root/'spin.so').resolve())).eval_orbits
fn.argtypes=[c_int]*4+[c_void_p]*9
fn.restype=None
scale=0.5*np.sqrt(26.)*(K[abc[:,starts]]**2).sum((0,2))
def orbits(x,v,par=None):
    x=np.ascontiguousarray(x,dtype=float)
    v=np.ascontiguousarray(v,dtype=float)
    assert x.shape==(len(x),26,2) and v.shape==(len(x),52)
    n=12 if par is None else 1
    assert par is None or par.shape==(12,)
    coeff=np.repeat((np.ones(12) if par is None else par)/scale/sizes,sizes)
    ids=np.repeat(np.arange(12)%n,sizes)
    terms=np.ascontiguousarray(np.column_stack([abc.T,ids]),dtype=np.int32)
    g=np.zeros((len(x),n,52))
    H=np.zeros((len(x),n,52,52));D=np.zeros_like(H)
    fn(len(x),len(K),len(ids),n,*(a.ctypes.data for a in (K,signs,terms,coeff,x,v,g,H,D)))
    return g,H,D
def joint_derivatives(x,u,v):
    g,h,d=orbits(x,v)
    F,_=fields(x,v,select(idx),False)
    G=g*scale[:,None]
    lin,quad=coulomb(x,g.transpose(0,2,1))
    tr=np.trace(h,axis1=2,axis2=3)
    dg=np.trace(d,axis1=2,axis2=3)
    hu=(h@u[:,None,:,None])[...,0]
    a,b=h.reshape(len(x),12,-1),d.reshape(len(x),12,-1)
    hd=gram(a,b)
    l=np.concatenate([2*F,tr],axis=1)
    ll=np.zeros((len(x),24,24))
    ll[:,12:,12:]=-gram(a,a)
    c=np.zeros_like(l)
    c[:,:12]=2*(G*(u-v)[:,None]).sum(2)/DEN
    c[:,12:]=lin-(2*(hu*u[:,None]).sum(2)+dg)/DEN
    cc=np.zeros_like(ll)
    cc[:,:12,:12]=2*gram(G,G)/DEN
    cc[:,:12,12:]=-4*gram(G,hu)/DEN
    cc[:,12:,:12]=cc[:,:12,12:].transpose(0,2,1)
    cc[:,12:,12:]=quad+(6*gram(hu,hu)+hd+hd.transpose(0,2,1))/DEN
    return l,ll,1e6*c,1e6*cc
def calc_joint(seed):
    z=dict(np.load(root/f'base{seed}.npz'))
    wt=np.exp(z['log']-z['log'].max())
    wt/=wt.mean()
    e=z['e']-np.mean(wt*z['e'])
    a,b,c,d=map(np.concatenate,zip(*(joint_derivatives(*(z[k][sl] for k in ['x','u','v'])) for sl in np.array_split(np.arange(len(e)),300))))
    a-=wt@a/len(e)
    f=wt[:,None]*(c+e[:,None]*a)
    cross=c[:,:,None]*a[:,None,:]
    h=d+cross+cross.transpose(0,2,1)+e[:,None,None]*(a[:,:,None]*a[:,None,:]+b)
    result=dict(forces=f.reshape(24,400,24).mean(1),h=np.einsum('n,nij->ij',wt,h)/len(e),cov=(wt*a.T)@a/len(e))
    np.savez(root/f'fit{seed}.npz',**result)
    print(seed,flush=True)
def finite(x,u,v,w,par):
    g,H,D=orbits(x,v,par)
    A=H[:,0]+np.eye(52)
    sign,log=np.linalg.slogdet(A)
    assert (sign>0).all()
    inv=np.linalg.inv(A)
    new=(inv@u[...,None])[...,0]
    dl=(inv*D[:,0]).sum((1,2))
    delta=((new-u)*(new+u)).sum(1)-dl
    c=delta/DEN+potential(x+g.reshape(x.shape))-w
    return np.column_stack([log,c*1e6])
def single(x,u,v,w,theta):
    a,p=theta[:12],theta[12:]
    F,G=fields(x,v,select(idx),True)
    b=G@a
    delta=finite(x,u+b,v,w,p)
    delta[:,0]+=2*F@a
    delta[:,1]+=1e6/DEN*(b*(2*(u-v)+b)).sum(1)
    return delta
def check_joint():
    z=np.load(root/'base642817.npz')
    x,u,v,w=[z[k][:8] for k in ('x','u','v','w')]
    l,ll,c,cc=joint_derivatives(x,u,v)
    rng=np.random.default_rng(1129)
    for i in range(4):
        p=rng.normal(size=24)*np.repeat([.06,.4],12)
        t=.004
        a,b=[single(x,u,v,w,p*r) for r in (t,-t)]
        for val,pred in [((a-b)/(2*t),np.column_stack([l@p,c@p])),((a+b)/(t*t),np.column_stack([p@ll@p,p@cc@p]))]:
            print('Errors',abs(val-pred).max(0),flush=True)
            np.testing.assert_allclose(val,pred,rtol=.0001,atol=1e-5)
def check():
    z=dict(np.load(root/'base642817.npz'))
    x,u,v,w=[z[k][:8] for k in ('x','u','v','w')]
    g,h,d=orbits(x,v)
    y,df=fields(x,v,select(idx),True)
    np.testing.assert_allclose(g,df.transpose(0,2,1)/scale[:,None],atol=1e-13)
    step=1e-7
    a,b=[orbits(x+t*v.reshape(x.shape),v) for t in (step,-step)]
    np.testing.assert_allclose((a[0]-b[0])/(2*step),(h@v[:,None,:,None])[...,0],atol=1e-8)
    np.testing.assert_allclose((a[1]-b[1])/(2*step),d,atol=1e-6)
    assert abs(g.reshape(len(x),12,26,2).sum(2)).max()<1.e-13
    flip=np.roll(x,13,axis=1)
    np.testing.assert_allclose(fields(flip,v,select(idx))[0],y,atol=1e-13)
    np.testing.assert_allclose(orbits(flip,v)[0],np.roll(g,26,axis=2),atol=1e-13)
if __name__=='__main__':
    print(idx,flush=True)
    check()
    check_joint()
    with ProcessPoolExecutor(4) as pool:list(pool.map(calc_joint,trainids))
