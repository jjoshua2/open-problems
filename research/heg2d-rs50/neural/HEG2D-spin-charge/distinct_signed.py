# SPDX-License-Identifier: Apache-2.0
"""Separate coincident-index terms from the mixed charge-spin-spin wave.
An auxiliary zero mode (sqrt N) encodes a pair as a triple for the C++ kernel.
"""
from fit_signed import *
from replay_triads import pair
active=np.array([7,10,11])
assert all(keys[idx[i]][0]==(0,-3,0) for i in active)
Q,S,T,beg,num=select(idx[active])
m=len(Q)
Qaug=np.ascontiguousarray(np.vstack((Q,-Q,[0.,0.])),dtype=float)
Saug=np.ascontiguousarray(np.vstack((S,S,np.ones(26)/np.sqrt(26.))),dtype=float)
assert len(Qaug)<=256
def component(x,v,par,part):
    assert abs(par).sum()<.48 and np.array_equal(par[active],par[par!=0])
    z=np.repeat(par[active]/scale[active]/num,num)
    # Charge-spin-spin indices. Equal spin indices produce charge power.
    # A charge index equal to a spin index produces the other spin power.
    blocks=[];weights=[]
    if part in ('full','distinct'):
        blocks.append(T)
        weights.append(z)
    for i,a in enumerate(T):
        if part in ('pairs','distinct') or (part=='charge' and i==0) or (part=='spin' and i!=0):
            blocks.append(np.stack([a,a+m,np.full_like(a,2*m)]))
            weights.append(z*(-1 if part=='distinct' else 1)/26)
    terms=np.concatenate(blocks,axis=1).T
    terms=np.ascontiguousarray(np.column_stack([terms,np.zeros(len(terms))]),dtype=np.int32)
    coeff=np.concatenate(weights)
    g=np.zeros((len(x),52))
    H=np.zeros((len(x),52,52));D=np.zeros_like(H)
    x=np.ascontiguousarray(x,dtype=float)
    v=np.ascontiguousarray(v,dtype=float)
    assert x.shape==(len(x),26,2) and v.shape==(len(x),52)
    fn(len(x),len(Qaug),len(terms),1,*(a.ctypes.data for a in (Qaug,Saug,terms,coeff,x,v,g,H,D)))
    return g,H,D
def check():
    z=np.load(root/'base642817.npz')
    x,v=z['x'][:5],z['v'][:5]
    for name in ('shared','axial'):
        par=np.load(root/'models.npz')[name][12:]
        c={k:component(x,v,par,k) for k in ('full','pairs','distinct','spin','charge')}
        for i,a in enumerate(orbits(x,v,par)):
            np.testing.assert_allclose(a[:,0],c['full'][i],atol=1e-12)
            np.testing.assert_allclose(a[:,0],c['distinct'][i]+c['pairs'][i],atol=1e-12)
            np.testing.assert_allclose(c['pairs'][i],c['charge'][i]+c['spin'][i],atol=1e-12)
        # Brute force sum over ordered triples of different electrons.
        def scalar(y):
            wave=S[None]*np.exp(1j*(Q@y.transpose(0,2,1)))
            i,j,k=np.indices((26,26,26))
            mask=(i!=j)&(j!=k)&(k!=i)
            val=np.einsum('nti,ntj,ntk,ijk->nt',*(wave[:,a] for a in T),mask,optimize=True).real
            return val@np.repeat(par[active]/scale[active]/num,num)
        step=1.e-7
        dr=(scalar(x+step*v.reshape(x.shape))-scalar(x-step*v.reshape(x.shape)))/(2*step)
        np.testing.assert_allclose(dr,(c['distinct'][0]*v).sum(1),atol=1.e-9,rtol=1.e-6)
def measure(x,u,v,w,par,part):
    g,h,d=component(x,v,par,part)
    A=h+np.eye(52)
    sign,l=np.linalg.slogdet(A)
    assert (sign==1).all()
    inv=np.linalg.inv(A)
    r=(inv@u[...,None])[...,0]
    delta=((r-u)*(r+u)).sum(1)-(inv*d).sum((1,2))
    return np.column_stack([l,1e6*(delta/DEN+potential(x+g.reshape(x.shape))-w)])
parts=['pairs','distinct','charge','spin']
def piece(args):
    s,i=args
    z=np.load(root/f'base{s}.npz')
    a=[z[k][i:i+1200] for k in ('x','u','v','w')]
    par=np.load(root/'models.npz')['shared'][12:]
    def chunk(sl):
        return np.stack([measure(*(r[sl] for r in a),par,part) for part in parts],axis=1)
    return np.concatenate([chunk(slice(j,j+80)) for j in range(0,1200,80)])
def run(seeds):
    with ProcessPoolExecutor(7) as pool:
        jobs=pool.map(piece,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            z=np.load(root/f'base{s}.npz')
            base=np.column_stack([z['log'],z['e']]).reshape(24,400,2)
            vals=np.concatenate([next(jobs) for _ in range(8)])
            assert np.isfinite(vals).all()
            d={name:base+vals[:,j].reshape(24,400,2) for j,name in enumerate(parts)}
            np.savez_compressed(root/f'parts{s}.npz',**d)
            print(s,{k:np.round(pair(a,base),4).tolist() for k,a in d.items()},flush=True)
if __name__=='__main__':
    check()
    run(test+earlier)
