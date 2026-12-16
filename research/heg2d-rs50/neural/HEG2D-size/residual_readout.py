# SPDX-License-Identifier: Apache-2.0
"""Refit all 64 output coefficients by a regularized kinetic step on half of the chains."""
from residual_score import *
sets=['trishort30:8','metric:16','tri42:16']
def feature(x,tri,r):
    star,beta=cell26.geometry(tri)[2:4]
    w,bb,a=cell26.params(tri,r,False)[10:13]
    ii,jj=np.triu_indices(26,1)
    channel=((ii<13)!=(jj<13)).astype(int)
    ph=2*np.pi*(x[:,ii]-x[:,jj])@star.T
    dist=beta*26/(2*np.pi**2)*(1-np.cos(ph)).sum(2)
    grad=beta*26/np.pi*(np.sin(ph)@star)
    z=(dist[:,:,None]-cell26.nn.CENTERS)/cell26.nn.WIDTHS
    q=.5*np.exp(-.5*z*z)
    dq=-q*z/cell26.nn.WIDTHS
    Q=np.zeros((len(x),26,2,6))
    np.add.at(Q,(slice(None),ii,channel),q)
    np.add.at(Q,(slice(None),jj,channel),q)
    T=np.tanh(Q.reshape(-1,26,12)@w+bb)
    dT=1-T*T
    G=np.zeros((len(x),26,2,len(a)))
    for h in (0,1):
        sel=channel==h
        i,jj0=ii[sel],jj[sel]
        b=(dq[:,sel]@w[6*h:6*h+6])*(dT[:,i]+dT[:,jj0])
        for k in range(2):
            V=b*grad[:,sel,k,None]
            np.add.at(G[:,:,k],(slice(None),i),V)
            np.add.at(G[:,:,k],(slice(None),jj0),-V)
    gg,dg=ret.profile(x,tri,r)
    return np.column_stack([gg,T.sum(1)]),np.concatenate([dg[:,:,None],G.reshape(-1,52,len(a))],axis=2)
def block(x,u,tri,r,m):
    f,g=feature(x,tri,r)
    v=arm(m,r)
    A=cb.features(x,tri,r)[1][:,:,:10]@v
    R=np.concatenate([(u+A)[:,:,None],g],axis=2)
    y=x.copy()
    for i in range(m):
        d,H,_=cb.tensor(tri)(y,np.zeros_like(u))
        J=np.eye(52)+H/8
        R=np.linalg.solve(J,R)
        y+=d.reshape(y.shape)/8
    s=1.e6/(52*26*np.pi*r*r)
    mul=lambda a,b:np.einsum('ni,nij->nj',a,b)
    l=2*s*(mul(R[:,:,0],R[:,:,1:])-mul(u,g))
    h=s*(R[:,:,1:].transpose(0,2,1)@R[:,:,1:])
    return f,l,h
def solve(D,K):
    k=K[1:,1:]
    vals,U=np.linalg.eigh(k)
    r=1.e-4*vals.max()
    H=k+r*np.eye(len(k))
    b=-.5*np.linalg.solve(H,D[1:])
    z=-np.linalg.solve(H,K[1:,0])
    unreg=1.-np.sum((U.T@K[1:,0])**2/np.maximum(vals,vals.max()*1.e-12))/K[0,0]
    d=K[0,0]+K[0,1:]@z
    amp=np.clip(-.5*(D[0]+D[1:]@z)/d,-1.,1.)
    pred=dict(base=0*D,add=np.eye(len(D))[0],tune=np.r_[0.,b],forced=np.r_[1.,b+z],
              compensate=np.r_[1.,z],free=np.r_[amp,b+amp*z])
    return dict(coef=pred,relative_ridge=r,retained=d/K[0,0],retained_unreg=unreg)
def build(s):
    name,m=s.split(':')
    m=int(m)
    tri,r,rows,sh,_,_=cb.source(name)
    x,u=cb.positions(rows.reshape(-1,106),26)
    raw,p=load(s)
    f,l,h=[np.vstack(a) for a in zip(*[block(x[i:i+32],u[i:i+32],tri,r,m) for i in range(0,len(x),32)])]
    e=raw[:,:,1].ravel()
    w=weights(raw[:,:,0].ravel())
    tr=(np.arange(len(x))//80)%4<2
    w=w*tr/(w@tr)
    D=w@l+2*(w*(e-w@e))@f
    K=np.einsum('i,ijk->jk',w,h)
    coeff=solve(D,K)['coef']
    coef0=cell26.params(tri,r,False)[12]
    a=np.r_[0.,coef0]
    check=np.column_stack([f[:,0],f@a,l[:,0],l@a,h[:,0,0],h[:,0]@a,(h@a)@a])
    err=np.max(abs(check-raw[:,:,2:].reshape(-1,7)))
    assert err<1e-6
    center=cell26.geometry(tri)[0].sum(0)/2
    scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    y=(center+scales[:,None,None,None]*(x[::80][:8]-center)).reshape(-1,26,2)
    F=feature(y,tri,r)[0].reshape(-1,8,len(a))
    pressure=2*(F[1:]-F[:1]).reshape(-1,len(a))
    np.testing.assert_allclose(pressure@a,p[:,2],atol=1.e-8)
    Q={k:cb.cost(raw[:,:,:2],f,l,h,b) for k,b in coeff.items()}
    np.savez_compressed(folder/(name+'_readout.npz'),D=D,K=K,P=pressure,error=err,**Q)
def summarize(s):
    name=s.split(':')[0]
    z=np.load(folder/(name+'_readout.npz'))
    d=solve(z['D'],z['K'])
    a,p=load(s)
    assert z['error']<1.e-6
    np.testing.assert_allclose(z['add'],cost(a,1.,0.),atol=1.e-7,rtol=0)
    ok=cs.safety(name)['ok'] and max(json.loads((cb.root/(name+'_checks.json')).read_text())['pressure'].values())<0
    press={k:(p[:,0]+z['P']@v).max() for k,v in d['coef'].items()}
    d['pressure']=press
    print(name,d['retained'],d['retained_unreg'],d['coef']['free'][0],flush=True)
    for label,sel in [('train',np.arange(24)%4<2),('test',np.arange(24)%4>=2)]:
        out={}
        for k,jj in [('base','add'),('base','compensate'),('base','tune'),('base','free'),('tune','forced'),('tune','free')]:
            g=cs.compare([z[k][sel],z[jj][sel]],{0:1,1:-1},ok and max(press[k],press[jj])<0)
            out[k+'_'+jj]=g
        d[label]=dict(arms={k:cs.describe(z[k][sel]) for k in press},gains=out)
        print(label,[(k,np.round(g['value'],2).tolist(),g['admit']) for k,g in out.items()],flush=True)
    return d
if __name__=='__main__':
    for s in sys.argv[1:] or sets:
        build(s)
        save(folder/(s.split(':')[0]+'_readout.json'),summarize(s))
