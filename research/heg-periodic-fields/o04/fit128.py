from compete import *
def fitstep128(m,p,y):
    # Exact log-score gradient, Dirichlet step for the amplitude, signed Ritz block for nodes.
    y=y.reshape(-1,263);x=y[:,7:];e=y[:,5];E=e-e.mean();n=len(e)
    z,F=m.call(p,x,True)
    assert np.max(abs(e-(y[:,4]-m.K*(z[:,1]+(z[:,3:]**2).sum(1)))))<1e-4
    # Verify batched feature strides against directional differences, including the last row.
    dx=np.sin(np.arange(25))*.0000005;dp=np.zeros_like(p);dp[1:19]=dx[1:19]
    ids=np.r_[0,2,len(x)-1]
    u=m.call(p+dp,x[ids])[0]-m.call(p-dp,x[ids])[0]
    assert abs(u[:,np.r_[0,3:259]]/2-dx[1:19]@F[ids,1:19]).max()<1.e-8
    cols=np.r_[2:(10 if m.u==64 else 19),19:25]
    cols=cols[cols!=10]
    Z=F[:,19:,0].copy();mu=Z.mean(0)
    a=Z@p[89:95]+p[98];d=1/np.hypot(1.,a)
    F[:,19:,0]-=mu
    F[:,19:,1:]=d[:,None,None]*F[:,19:,1:]-(a*d**3)[:,None,None]*(Z-mu)[:,:,None]*(p[89:95]@F[:,19:,1:])[:,None,:]
    F[:,19:,0]*=d[:,None]
    F=F[:,cols];A=F[:,:,0].copy();A-=A.mean(0)
    G=m.K*(F[:,:,1:]@F[:,:,1:].transpose(0,2,1)).mean(0)
    idx=([0] if m.crystal else [])+[95,96,97]
    def rel(q,center=False):
        t=m.call(q,x)[0];dl=t[:,0]-z[:,0];r=t[:,2]*z[:,2]*np.exp(dl-(dl.max() if center else 0.))
        h=y[:,4]-m.K*(t[:,1]+(t[:,3:]**2).sum(1))-e.mean()
        return np.c_[r,h*r]
    S=[]
    for k in idx:
        v=np.zeros(len(p));v[k]=1.e-4
        S.append((rel(p+v)-rel(p-v))/2.e-4)
    B,H=np.stack(S,axis=1).transpose(2,0,1)
    H-=E[:,None]*B.mean(0);B-=B.mean(0)
    M=B.T@H/n;C=A.T@H/n
    Q=np.block([[(M+M.T)/2,C.T],[C,G]])
    O=np.c_[B,A];b=O.T@E/n
    scale=np.sqrt(np.maximum(abs(Q.diagonal()),1e-6));qn=Q/np.outer(scale,scale)
    D=np.diag(np.r_[[.16]*len(idx),[.012]*len(cols)])
    lam,U=np.linalg.eigh(qn+D)
    t=-(U@((U.T@(b/scale))/np.maximum(lam,.015)))/scale
    t*=min(.85,.29/max(1e-8,np.std(O@t)),.4/max(1.e-8,np.std(Z@t[-6:])),.35/max(1.e-8,abs(t[:len(idx)]).max()))
    q=p.copy();q[idx]+=t[:len(idx)];q[np.where(cols<19,cols,cols+70)]+=t[len(idx):]
    q[98]-=mu@t[-6:]
    test=rel(q,True);w=test[:,0]**2
    return q,dict(gain=-(test[:,0]@test[:,1])/w.sum(),norm=np.std(O@t),ess=w.mean()**2/(w*w).mean(),node=t[:len(idx)],eig=lam[0])
