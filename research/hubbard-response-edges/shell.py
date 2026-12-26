"""Paired shell rotations on the two frozen spin-mixed states."""
import numpy as np
import sys, time
from sampler import State, load, vectors, jk

def shell(d):
    lx,ly=map(int,d['lattice'])
    L=lx*ly
    x,y=np.indices((lx,ly)).reshape(2,L)
    phase=2*np.pi*(np.outer(x,x)/lx+np.outer(y,y)/ly)
    e=-2*(np.cos(2*np.pi*x/lx)+np.cos(2*np.pi*y/ly))
    ef=np.sort(e)[int(d['N'])//2-1]
    tied=np.abs(e-ef)<1e-8
    assert tied.sum()==4 and (e<ef-1e-8).sum()==int(d['N'])//2-1
    ph=np.exp(1j*phase)/np.sqrt(L)
    b=(ph*np.exp(-.4*np.maximum(0,ef-e)))@ph.T.conj()
    assert abs(b.imag).max()<1e-12
    B=np.kron(np.eye(2),b.real)
    a=d['Phi']
    assert abs(B@a-d['bPhi'][0]).max()<1e-12
    # Real standing waves spanning the +/- pairs, then duplicate for spin.
    q=ph[:,tied&(x==1)]
    F=np.kron(np.eye(2),np.sqrt(2)*np.hstack((q.real,q.imag)))
    g=a.T@F
    w,u=np.linalg.eigh(g.T@g)
    assert np.allclose(F.T@F,np.eye(8)) and w[4]-w[3]>.01
    O=g@u/np.sqrt(w)
    V=(F@u-a@(g@u))/np.sqrt(1-w)
    assert max(abs(O.T@O-np.eye(8)).max(),abs(a.T@V).max(),abs(V.T@V-np.eye(8)).max())<1e-11
    return w,O,V,B

def moved(d,tlo,thi):
    w,O,V,B=shell(d)
    a=d['Phi']+(V*np.repeat([tlo,thi],4))@O.T
    return dict(d,Phi=a,bPhi=(B@a)[None])

def calculate(ly,seed,shifts=8,eps=.05):
    t=time.time()
    d=load(ly)
    print(ly,'squared projections',shell(d)[0],flush=True)
    name=f'{ly}_{seed}'
    X=np.load(name+'_x.npz')['X']
    for group,(i,j) in enumerate([(1,1),(1,-1)]):
        for sign in [1,-1]:
            st=State(moved(d,sign*i*eps,sign*j*eps))
            o=st.orbit(X,False) if shifts==8 else st.val(X,False)[...,None,:]
            assert np.max(abs(st.shift(X[0],8,False)-o[0,:,0]))<1e-7
            np.savez(f'{name}_v{group}_{sign}_{shifts}',o=o,eps=eps)
            print(name,group,sign,shifts,time.time()-t,flush=True)

def response(name,shifts,project,draws=None):
    o=np.load(name+'.npz')['o'][:draws,:,:shifts]
    a,h,norm=vectors(o)
    if project:
        a=a.sum(-1,keepdims=True)
        h=h.sum(-1,keepdims=True)
    w=(a*a).sum(-1)
    n=(a*h).sum(-1)
    print(name,shifts,'projected',project,'shape',n.shape,flush=True)
    for g in [0,1]:
        cols=[]
        for s in [1,-1]:
            z=np.load(f'{name}_v{g}_{s}_{shifts}.npz')
            eps=float(z['eps'])
            v=vectors(z['o'][:len(o)],norm)[0]
            cols.append(v.sum(-1,keepdims=True) if project else v)
        for k,y in enumerate([(cols[0]-cols[1])/(2*eps),(cols[0]+cols[1]-2*a)/(2*eps**2)]):
            c=(a*y).sum(-1)
            b=(h*y).sum(-1)
            m=(y*y).sum(-1)
            def estimator(vals):
                N,W,C,B,M=vals.T
                length=np.sqrt(M/W-(C/W)**2)
                return np.stack((N/W,2*(B/W-C*N/W**2),length,2*(B/W-C*N/W**2)/length),-1)
            data=np.stack([n,w,c,b,m],-1).sum(0)
            total=data.sum(0)
            avg=estimator(total)
            lc=estimator(total-data)
            err=np.std(lc,axis=0)*np.sqrt(len(lc)-1)
            print(g,k,'grad length normalized',avg[1:],'se',err[1:],'z',round(avg[1]/err[1],2),
                  'largest fraction',round(m.max()/m.sum(),5))
if __name__=='__main__':
    calculate(*map(int,sys.argv[1:]))
