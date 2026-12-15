# SPDX-License-Identifier: Apache-2.0
"""Joint Rayleigh-quotient derivatives for normalized coordinate shifts and raw charge amplitudes."""
from flow_fit import *
out=Path('combined')
new=[643021,643022]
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
    z=dict(np.load(folder/f'prep{seed}.npz'))
    e=z['e']-z['e'].mean()
    a,b,c,d=map(np.concatenate,zip(*(joint_derivatives(*(z[k][sl] for k in ['x','u','v'])) for sl in np.array_split(np.arange(len(e)),300))))
    a-=a.mean(0)
    f=c+e[:,None]*a
    cross=c[:,:,None]*a[:,None,:]
    h=d+cross+cross.transpose(0,2,1)+e[:,None,None]*(a[:,:,None]*a[:,None,:]+b)
    result=dict(forces=f.reshape(24,400,24).mean(1),h=h.mean(0),cov=a.T@a/len(e))
    ref=np.load(folder/f'fit{seed}.npz')
    for name,y in result.items():
        np.testing.assert_allclose(y[-ref[name].shape[0]:,12:],ref[name],atol=2.e-9,rtol=1e-9)
    np.savez(out/f'fit{seed}.npz',**result)
    print(seed,'old block verified',flush=True)
def single(x,u,v,w,theta):
    a,p=theta[:12],theta[12:]
    F,G=fields(x,v,select(idx),True)
    b=G@a
    delta=finite(x,u+b,v,w,p)
    delta[:,0]+=2*F@a
    delta[:,1]+=1e6/DEN*(b*(2*(u-v)+b)).sum(1)
    return delta
def check_joint():
    z=np.load(folder/'prep642817.npz')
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
if __name__=='__main__':
    check_joint()
    with ProcessPoolExecutor(4) as pool:list(pool.map(calc_joint,fitseeds))
