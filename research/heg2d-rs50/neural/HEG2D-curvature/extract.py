# SPDX-License-Identifier: Apache-2.0
"""Build small response matrices from previously sampled square cells."""
import ctypes as ct
import os,sys,time
from pathlib import Path
import numpy as np
from common import dims,par,pair,fields
from build import potential,tau50
from transport import energy

T,C,B=[Path(os.environ[k]) for k in ('T','C','B')]
labels=['21_P_21_0_75','37_P_37_0_40','37_P_37_0_75','fresh37_P_37_0_40',
        'fresh37_P_37_0_75','42_P_21_21_50','fresh42_P_21_21_50',
        '648113','648114','648221','648222']
dot=lambda x,y:np.einsum('ni,ni->n',x,y)
mul=lambda a,x:(a@x[...,None])[...,0]

def split_curvature(x):
    n=x.shape[1]
    f=np.zeros((len(x),2))
    b=np.zeros((len(x),2*n,2))
    fn=ct.CDLL('./radial.so').partition
    fn.argtypes=[ct.c_int,ct.c_int,ct.c_double]+[ct.c_void_p]*4
    fn.restype=None
    fn(len(x),n,n/26,*(a.ctypes.data for a in (par,x,f,b)))
    return f,b

def terms(x,up,rs,L,duration,detail=False):
    count,n,_=x.shape
    m=2*n
    assert x.flags.c_contiguous and x.dtype==np.float64
    t=tau50*(rs/50)**1.5
    k=-L**2*duration/(2*t)
    E,dE=potential(x,L,t)
    f,b,g,H,_=fields(x,np.zeros((count,m)),n/26)
    dH=fields(x,g,n/26)[4]
    fn=ct.CDLL('./radial.so').edges
    fn.argtypes=[ct.c_int]*3+[ct.c_double]+[ct.c_void_p]*6
    fn.restype=None
    diag,grad,s,J=[np.zeros((count,*shape)) for shape in ((2,),(m,2),(m,),(m,m))]
    fn(count,n,up,n/26,*(a.ctypes.data for a in [par,x,diag,grad,s,J]))
    h=mul(H,g)
    c=duration*np.sqrt(rs/50)
    # Columns: Coulomb, full square, diagonal, signed diagonal,
    # signed field square, mixed fields, curvature, six radial controls.
    F=np.column_stack([-t*duration*E[:,2],k*dot(g,g),k*diag,k*dot(s,s),k*dot(s,g),k*dot(g,h),c*f])
    G=np.concatenate([np.stack([-t*duration*dE[:,:,2],2*k*h],axis=2),k*grad,
          np.stack([2*k*mul(J,s),k*(mul(H,s)+mul(J,g)),k*(2*mul(H,h)+mul(dH,g))],axis=2),c*b],axis=2)
    if up==n:
        np.testing.assert_allclose(F[:,[3,4,5]],F[:,[2,1,1]],atol=1.e-11,rtol=0)
        np.testing.assert_allclose(G[:,:,[3,4,5]],G[:,:,[2,1,1]],atol=1.e-9,rtol=0)
    if detail:
        d,r=split_curvature(x)
        F[:,3:5]=k*d
        G[:,:,3:5]=k*r
    return F,G

def chunk(n,up,rs,L,duration,x,u,v,e,log,check,detail=False):
    x=x.copy()
    F,G=terms(x,up,rs,L,duration,detail)
    if check:
        rng=np.random.default_rng(734)
        y=x[:4]
        for _ in range(2):
            z=rng.normal(size=y.shape)
            z/=np.linalg.norm(z)
            a=2.e-6
            fd=(terms(y+a*z,up,rs,L,duration,detail)[0]-terms(y-a*z,up,rs,L,duration,detail)[0])/(2*a)
            np.testing.assert_allclose(fd,np.einsum('ni,nij->nj',z.reshape(4,-1),G[:4]),atol=4.e-7,rtol=1.e-5)
        shifted=(y+.62)%1
        shifted[:,[0,1]]=shifted[:,[1,0]]
        np.testing.assert_allclose(terms(shifted,up,rs,L,duration,detail)[0],F[:4],atol=1e-9,rtol=0)
    h=duration/8
    y=x.copy()
    R=np.concatenate([u[:,:,None],G],axis=2)
    lin=np.einsum('ni,nij->nj',v,G)
    delta=-dot(u,u)
    for j in range(8):
        _,_,g,H,D=fields(y,v,n/26)
        J=np.eye(2*n)+h*H
        sign,ld=np.linalg.slogdet(J)
        assert np.all(sign==1)
        inv=np.linalg.inv(J)
        R=inv@R
        v=mul(J,v)
        delta-=h*np.einsum('nij,nij->n',inv,D)
        log=log+ld
        y+=h*g.reshape(x.shape)
    r,U=R[:,:,0],R[:,:,1:]
    scale=1.e6/(2*n*L**2)
    e0=e+scale*(delta+dot(r,r))+1.e6*(energy(y,L)-energy(x,L))
    linear=2*scale*(np.einsum('ni,nij->nj',r,U)-lin)
    K=scale*(U.transpose(0,2,1)@U)
    return np.column_stack([log,e0,F,linear,K[:,*np.triu_indices(F.shape[1])]])

def process(label,detail=False,alternate=False):
    legacy=label.isdigit()
    if legacy:
        n,up,rs,duration=26,13,50,1.6
        L=rs*np.sqrt(n*np.pi)
        if alternate:duration=1.
        a=np.load(B/f'phys{label}.npz')
        ids=np.arange(9600).reshape(24,400)[:,5 if detail else 0::10].ravel()
        data=[a[k][ids].copy() for k in ('x','u','v','e','log')]
        ref=np.load(B/f'arms{label}.npz')['wide8'][:,5 if detail else 0::10]
        theta=np.r_[1.,1.,np.zeros(11)]
    else:
        fresh=label.startswith('fresh')
        s=label.removeprefix('fresh')
        n,rs,L=dims(s)
        up=int(s.split('_')[2])
        duration=1.
        if alternate:duration=1.6
        raw=np.load(T/'data'/f'{label}.npz')
        # Same subset as the density profile for a pointwise regression test.
        r=raw['rows'][:,6 if detail else 2::8].reshape(-1,4*n+2)
        x=r[:,2:2+n*2].copy().reshape(-1,n,2)
        u=r[:,2+n*2:].copy()
        data=[x,u,u,r[:,0].copy(),np.zeros(len(x))]
        if detail:
            ref=np.zeros((32,40,2))
            theta=np.r_[0.,1.,np.zeros(5),pair]
            if not alternate:
                a=np.load(T/'data'/(('repeat_' if fresh else 'series_')+s+'.npz'))
                ref=a['fixed'][:,6::8] if fresh else a['local1_old'][:,3::4]
        elif up==n:
            from profile_time import evaluate
            ref=evaluate(np.load(C/'profile'/f'{label}.npz')['poly'],1.,1.)
            theta=np.r_[1.,1.,np.zeros(11)]
        else:
            a=np.load(T/'data'/(('repeat_' if fresh else 'series_')+s+'.npz'))
            ref=a['fixed'][:,2::8] if fresh else a['local1_old'][:,1::4]
            theta=np.r_[0.,1.,np.zeros(5),pair]
    z=np.vstack([chunk(n,up,rs,L,duration,*(x[i:i+32] for x in data),i==0,detail)
                 for i in range(0,len(data[0]),32)])
    assert np.isfinite(z).all() and z.shape[1]==119
    from analyze import unpack,evaluate
    test=evaluate(unpack(z.reshape(*ref.shape[:2],-1)),theta)
    if alternate:
        # Finite differences at both durations. No archived comparator for this step length.
        err=np.array([])
        print(label,'alternate',round(time.process_time(),2),flush=True)
        np.savez_compressed('duration/'+label+'.npz',z=z.reshape(*ref.shape[:2],-1),error=err)
        return
    err=np.abs(test-ref).max(axis=(0,1))
    print(label,err,round(time.process_time(),2),flush=True)
    np.testing.assert_allclose(test,ref,rtol=0,atol=1.e-6)
    np.savez_compressed(('detail/' if detail else 'series/')+label+'.npz',z=z.reshape(*ref.shape[:2],-1),error=err)

if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'series'
    assert mode in ('series','detail','duration')
    Path(mode).mkdir(exist_ok=True)
    selected={'series':labels,'detail':labels[3:5]+[labels[6]]+labels[9:],
              'duration':labels[3:5]+labels[9:]}
    for label in sys.argv[2:] or selected[mode]:
        process(label,mode!='series',mode=='duration')
