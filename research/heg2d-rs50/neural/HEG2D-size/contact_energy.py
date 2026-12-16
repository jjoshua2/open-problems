# SPDX-License-Identifier: Apache-2.0
"""Conditional integration of a compact nodal perturbation, retaining the old measure."""
from size_rule import *
import os,sys
from scipy.special import logsumexp
from equations import weights
import forecast_new as fw

def pairs(x,up):
    n=x.shape[1]
    i,j=np.triu_indices(n,1)
    a=(i<up)==(j<up)
    i,j=i[a],j[a]
    d=x[:,i]-x[:,j]
    d-=np.rint(d)
    return i,j,d,np.linalg.norm(d,axis=2)

def geometry(x,up,R):
    i,j,d,r=pairs(x,up)
    row,z=np.nonzero(r<R)
    u=d[row,z]
    center=x[row,j[z]]+u/2
    direction=u/r[row,z,None]
    def rays(nodes):
        idx=np.arange(len(row))[:,None]
        a=np.broadcast_to(x[row,None],(len(row),len(nodes),*x.shape[1:])).copy()
        h=.5*nodes[None,:,None]*direction[:,None]
        a[idx,np.arange(len(nodes)),i[z,None]]=(center[:,None]+h)%1
        a[idx,np.arange(len(nodes)),j[z,None]]=(center[:,None]-h)%1
        return a.reshape(-1,*x.shape[1:])
    return row,rays

def quadrature(n,R):
    x,w=leggauss(n)
    t=(x+1)*R/2
    return t,t*w*R/2

def forward(x,u,n,r,L,up):
    # (m,2n,2) log gradients of both input states, identical positive outer term.
    t=tau50*(r/50)**1.5
    P,G=potential(x,L,t)
    D,H=fields(x,np.zeros_like(u[:,:,0].copy()),n/26)[2:4]
    a,b=reciprocal(r)[:2]
    f=-a*t*P[:,2]-b*L**2/(2*t)*dot(D,D)
    g=-a*t*G[:,:,2]-b*L**2/t*mul(H,D)
    C,dC=gauss(x,L,up,r/4)
    v=u+(g-dC)[:,:,None]
    y=x.copy()
    ld=np.zeros(len(x))
    for _ in range(8):
        D,H=fields(y,np.zeros((len(x),2*n)),n/26)[2:4]
        J=np.eye(2*n)+H/8
        sign,l=np.linalg.slogdet(J)
        assert (sign>0).all()
        v=np.linalg.solve(J,v)
        ld+=l
        y+=D.reshape(y.shape)/8
    Y,Q=gauss(y,L,up,r/4)
    return ld+2*(f+Y-C),v+Q[:,:,None],1e6*(energy(y,L)-energy(x,L))

def conditional(k,rows,core,par,outer,window=.8,count=6,den_nodes=14):
    n,r,up,L=box(k)
    patch=.08
    s=1e6/(2*n*L**2)
    X=positions(rows.reshape(-1,4*n+2),n)[0]
    row,rays=geometry(X,up,window*r/L)
    radial,w=quadrature(den_nodes,window*r/L)
    log0=lambda x:core.logpsi(x,*par,1.,0.)[1]
    plain=np.array([log0(x) for x in rays(radial)]).reshape(len(row),-1)
    den=logsumexp(2*plain+np.log(w),axis=1)
    radial,w=quadrature(count,patch*r/L)
    xy=rays(radial)
    outputs=[]
    offset=logsumexp(outer[:,:,0])-np.log(outer[:,:,0].size)
    for start in range(0,len(xy),32):
        x=xy[start:start+32]
        active=(pairs(x,up)[3]<patch*r/L).sum(1)
        assert active.min()>=1
        log=np.array([[core.logpsi(z,*par,1.,p)[1] for p in [0.,patch]] for z in x])
        u=np.array([[core.kinetic_with_grad(z,*par,1.,p)[1] for p in [0.,patch]] for z in x]).transpose(0,2,1)
        V=1e6*np.array([core.potential(z)/(n*L) for z in x])
        ld,v,dV=forward(x,u,n,r,L,up)
        a=np.arange(start,start+len(x))
        w0=np.exp(2*log-den[a//count,None])*w[a%count,None]/active[:,None]
        w1=w0*np.exp(ld[:,None]-offset)
        out=[]
        for weight,grad,pot in [(w0,u,V),(w1,v,V+dV)]:
            # Delta of Dirichlet forms, including regions where signs differ.
            e=pot[:,None]+s*np.sum(grad*grad,axis=1)
            out.extend([weight[:,0],weight[:,1]-weight[:,0],weight[:,1]*e[:,1]-weight[:,0]*e[:,0]])
        outputs.append(np.column_stack(out))
    a=np.vstack(outputs).reshape(len(row),count,2,3).sum(1)
    z=np.zeros((len(X),2,3))
    np.add.at(z,row,a)
    print(k,window,count,'tags',len(row),flush=True)
    return z.reshape(*rows.shape[:2],2,3)

def score(z,original):
    # Original rows are log weight and energy with mean weight 1.
    w=np.exp(original[:,:,0])
    e=original[:,:,1]
    def est(a,b,c):
        m=(b*c).sum()/b.sum()
        q,dm,de=a.sum((0,1))
        return np.array([q/b.sum(),dm/b.sum(),(m*dm-de)/(b.sum()+dm)])
    d=est(z,w,e)
    jk=np.array([est(*[np.delete(y,i,0) for y in (z,w,e)]) for i in range(len(z))])
    err=jk.std(axis=0,ddof=1)*(len(z)-1)/np.sqrt(len(z))
    q,dm,de=z.transpose(2,0,1)
    m=(w*e).sum()/w.sum()
    infl=(m*dm-de-d[2]*(w+dm)+dm.mean()*w*(e-m)/w.mean())/(w+dm).mean()
    err[2]=max(err[2],blocks(infl))
    def ess(v):
        u=v/v.sum()
        return [1/(u.size*np.sum(u*u)),u.sum(1).max()]
    return dict(core_probability=[d[0],err[0]],norm_delta=[d[1],err[1]],saving=[d[2],err[2]],
            loo=[jk[:,2].min(),jk[:,2].max()],splits=[est(z[i],w[i],e[i])[2] for i in splits if w[i].size],
            core_overlap=ess(q),global_overlap=ess(w+dm),peak_influence=abs(infl).sum(1).max()/abs(infl).sum())

def run(k,folder,window=.8,count=6):
    assert k in [development[0],development[1],development[4],development[5]]
    os.environ['HEG_INSTANCE']=str(old/'instances'/(k+'.json'))
    import _sampler as core
    rows=raw_data(k,folder)['rows']
    par=core.from_patunz(params(k))
    f=rows.reshape(-1,rows.shape[-1])
    base=np.stack([rows[:,:,0]*0,rows[:,:,0]],axis=2)
    arm=np.vstack([fw.batch(k,f[i:i+32])[:,7] for i in range(0,len(f),32)]).reshape(24,80,2)
    original=np.stack([base,arm],axis=2)
    original[:,:,1,0]-=logsumexp(arm[:,:,0])-np.log(len(f))
    z=conditional(k,rows,core,par,arm,window,count)
    Path('rare').mkdir(exist_ok=True)
    prefix='rare/'+k+'_'+folder+('' if (window,count)==(.8,6) else f'_{window}_{count}')
    np.savez_compressed(prefix+'.npz',z=z,original=original)
    report={j:score(z[:,:,i],original[:,:,i]) for i,j in enumerate(['plain','outer'])}
    save(prefix+'.json',report)
    print(k,report,flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],float(sys.argv[3]),int(sys.argv[4]))
