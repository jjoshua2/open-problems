# SPDX-License-Identifier: Apache-2.0
"""Unit-area square and triangular tori. All internal vectors are Cartesian in units of sqrt(area)."""
import numpy as np, json
from pathlib import Path
from numba import njit,prange
from scipy.interpolate import PchipInterpolator
import neural as nn
import bf_features as bf
from baseline import poly
from arc_density import native
from arc_score import locked
root=Path('cell')
N=26
def geometry(tri):
    A=np.array([[1.,0],[.5,np.sqrt(.75)]])/.75**.25 if tri else np.eye(2)
    R=np.linalg.inv(A)
    m=np.array([(a,b) for a in range(6) for b in range(-5,6) if a or b>0])
    g=m@R.T
    q=np.round((g*g).sum(1),11)
    ix=np.lexsort((m[:,1],m[:,0],q))
    q=q[ix]
    g=g[ix]
    assert q[5]<q[6]
    star=g[q==q[0]]
    weight=2/(len(star)*q[0])
    np.testing.assert_allclose(weight*star.T@star,np.eye(2),atol=1e-10)
    return A,R,star,weight,g[:6]*2*np.pi,2*np.pi*g[q<16],q[q<16]
def params(tri,r,guide=True):
    A,R,star,weight,K,G,q=geometry(tri)
    p=native(r/50)
    source=locked('balance')
    def lift(a):
        grid=np.sqrt([1,2,4,5,8,9,10,13,16])
        return PchipInterpolator(grid,np.r_[a,0.])(np.sqrt(q))
    cg=lift(p['p'][:8])
    if isinstance(guide,str):
        assert not tri
        actual=locked('fresh' if guide=='hold' else guide)
        cg+=lift(actual['proposal'])
        mult=1+actual.get('cap_shift',0.)
    elif guide:cg+=lift(np.array(source['proposal'])*np.sqrt(r/50))
    if not isinstance(guide,str):mult=1+source['cap_shift'] if guide else 1.
    return (A,R,star,weight,K,G,cg,lift(p['p'][8:16]),p['uc'],p['ec'],p['w'],p['bb'],p['a'],p['bc'],p['p'][16],mult)
@njit(cache=True)
def wave(x,par):
    A,R,star,beta,K,G,cg,mg,u,c,w,bb,a,bc,coeff,mult=par
    F=np.zeros((N,2))
    q=np.zeros((N,12))
    v=np.zeros((N,6,2))
    val=0.
    for i in range(N):
        for j in range(i):
            dx=x[i,0]-x[j,0]
            dy=x[i,1]-x[j,1]
            h=int((i<13)!=(j<13))
            # Nearest row first, then nearest point along that row. Both half spacings
            # need not exceed .5, so check the adjacent row toward the point too.
            row=np.rint(dy/A[1,1])
            for z in range(2):
                k=row if z==0 else row+(1 if dy>row*A[1,1] else -1)
                py=dy-k*A[1,1]
                if abs(py)>=.5:continue
                px=dx-k*A[1,0]
                px-=np.rint(px/A[0,0])*A[0,0]
                t=2*np.sqrt(px*px+py*py)
                if t>=1.:continue
                val+=poly(u[h],t)
                eta=poly(c[h],t)
                F[i,0]+=px*eta
                F[i,1]+=py*eta
                F[j,0]-=px*eta
                F[j,1]-=py*eta
                break
            s=0.
            ux=0.
            uy=0.
            for b in range(len(star)):
                ph=2*np.pi*(dx*star[b,0]+dy*star[b,1])
                s+=1-np.cos(ph)
                ux+=np.sin(ph)*star[b,0]
                uy+=np.sin(ph)*star[b,1]
            s*=beta*N/(2*np.pi**2)
            ux*=beta/(2*np.pi)
            uy*=beta/(2*np.pi)
            for l in range(6):
                f=.5*np.exp(-.5*((s-nn.CENTERS[l])/nn.WIDTHS[l])**2)
                q[i,6*h+l]+=f
                q[j,6*h+l]+=f
            for l in range(3):
                f=np.exp(-bf.BETA[l]*s)
                v[i,3*h+l,0]+=ux*f
                v[i,3*h+l,1]+=uy*f
                v[j,3*h+l,0]-=ux*f
                v[j,3*h+l,1]-=uy*f
    for b in range(len(G)):
        co=si=mco=msi=0.
        for i in range(N):
            ph=x[i,0]*G[b,0]+x[i,1]*G[b,1]
            sign=1 if i<13 else -1
            co+=np.cos(ph)
            si+=np.sin(ph)
            mco+=sign*np.cos(ph)
            msi+=sign*np.sin(ph)
        val+=cg[b]*(co*co+si*si-N)+mg[b]*(mco*mco+msi*msi-N)
    for i in range(N):
        cost=.5*coeff*(F[i,0]**2+F[i,1]**2)
        e=max(cost-4.,0.)
        val+=mult*(cost-e+e/np.sqrt(1+(e/4)**2))
    H=np.ones((N,9))
    H[:,1:]=np.tanh(q@bf.W+bf.B)
    y=x+F+bf.displacement(v,H,bc)
    val+=np.sum(np.tanh(q@w+bb)@a)
    sg=1.
    for i in range(2):
        ph=y[13*i:13*(i+1)]@K.T
        mat=np.ones((13,13))
        mat[:,1:7]=np.cos(ph)
        mat[:,7:]=np.sin(ph)
        s,l=np.linalg.slogdet(mat)
        sg*=s
        val+=l
    return sg,val

@njit(cache=True,parallel=True)
def draw(par,seed,warmup=4800):
    A,R=par[0],par[1]
    data=np.empty((24,80,54))
    rates=np.zeros((24,3))
    for i in prange(24):
        np.random.seed(seed+i)
        z=np.random.random((26,2))
        if i%2:z=.5+.14*(z-.5)
        x=z@A
        sg,l=wave(x,par)
        h=.009
        accepted=0
        for t in range(warmup+80*64):
            y=(((x+np.random.normal(0.,h,(26,2)))@R)%1.)@A
            sn,a=wave(y,par)
            if np.log(np.random.random())<2*(a-l):
                x,sg,l=y,sn,a
                if t<warmup:accepted+=1
                else:rates[i,0]+=1
            if t%4==3:
                j=np.random.randint(13)
                k=13+np.random.randint(13)
                y=x.copy()
                y[j]=x[k]
                y[k]=x[j]
                sn,a=wave(y,par)
                if np.log(np.random.random())<2*(a-l):
                    x,sg,l=y,sn,a
                    if t>=warmup:rates[i,1]+=1
            if t<warmup and t%100==99:
                h*=np.exp(.5*(accepted/100-.4))
                accepted=0
            if t>=warmup and (t+1-warmup)%64==0:
                j=(t+1-warmup)//64-1
                data[i,j,:52]=x.ravel()
                data[i,j,52]=sg
                data[i,j,53]=l
        rates[i,2]=h
    return data,rates/np.array([5120.,1280.,1.])
def sample(tri,r,seed,name):
    par=params(tri,r,not name.startswith("trishort"))
    data,rates=draw(par,seed)
    assert np.isfinite(data).all() and rates[:,0].min()>0
    print(name,rates.mean(0),flush=True)
    np.savez_compressed(root/(name+'.npz'),data=data,rates=rates,seed=seed,tri=tri,r=r)
if __name__=='__main__':
    import sys
    sample(bool(int(sys.argv[1])),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
