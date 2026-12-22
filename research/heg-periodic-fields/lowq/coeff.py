"""Profiled amplitude. The scalar solver uses only values and first spatial derivatives of three fields."""
from kernels import *
from scipy.optimize import minimize_scalar
def geometry(a,data):
    h=split(data,0);c=h[1].mean((0,1));tr=Paired(a,h,c)
    _,d,j=gate2(tr.x,0)
    G=np.einsum('a,aij->ij',d*d,tr.Q)
    X=tr.f.T@((d*j)[:,None]*tr.q0)
    G=(G+X+X.T+tr.f.T@((j*j*tr.norm0)[:,None]*tr.f))/tr.M
    b=tr.f.T@(d*(tr.e-tr.e.mean()))/tr.M
    # Half of the energy Hessian, including normalization and curvature of the gate.
    Z=d[:,None]*tr.f;Z-=Z.mean(0);e=tr.e-tr.e.mean()
    H=G+(2*Z.T@(e[:,None]*Z)+tr.f.T@((j*e)[:,None]*tr.f))/tr.M
    return c,G,b,H
def project(a,c,G,b,key,gauss,cut):
    cols=list(range(30))+[a.idx[v] for v in gauss]+[a.col+i for i,q in enumerate(a.qs) if q<cut]
    z=a.idx[key];j=np.array(cols)
    # Regularize around the previous function, with any omitted field removed.
    v=a.t.copy();v[np.setdiff1d(np.arange(len(v)),j)]=0.
    W=G[np.ix_(j,j)]
    h=np.linalg.solve(W+.012*np.diag(W.diagonal()),np.stack([(G@(a.t-v)-b)[j],-G[j,z]],1))
    v[j]+=h[:,0];d=np.zeros_like(v);d[j]=h[:,1];d[z]=1.
    return v,d
def path(a,data,c,v,d):
    e,F,Q=data;U=np.stack([a.t,v,d],1);f=(F-c)@U
    A=U.T@(Q@U)
    x,y,z=np.moveaxis(f,2,0);w0=a.offset+a.t@c;x=x+w0;y=y+w0
    old=np.arcsinh(x);h=1/np.hypot(1.,x);sl=slice(0,len(e)//2);te=slice(len(e)//2,None)
    def calc(t,mode='fit'):
        p=y+t*z;l=np.arcsinh(p);r=1/np.hypot(1.,p)
        j=-p*r**3;dr=(2*p*p-1)*r**5
        w=np.exp(2*(l-old))
        def dot(a,b):return np.einsum('...i,...ij,...j->...',a,A,b)
        g=np.stack([-h,r,r*t],-1)
        L=e+dot(g,g)
        if mode=='test':
            val=leave(e[te])-leave((w*L)[te])/leave(w[te])
            return val,w[te].mean()**2/np.mean(w[te]**2)
        m=lambda u:(w[sl]*u[sl]).sum()/w[sl].sum()
        E=m(L)
        if mode=='fit':return E-e[sl].mean()
        O=r*z;O=O-m(O);s=m(O*O);dE=L-E
        q=np.stack([np.zeros_like(r),j*z,j*z*t+r],-1)
        qq=np.stack([np.zeros_like(r),dr*z*z,dr*z*z*t+2*j*z],-1)
        r1=dot(g,q);D=m(dot(q,q))
        b=m(O*dE+r1);curv=D+m(O*O*dE+2*O*r1)
        newton=D+m((2*O*O+j*z*z)*dE+4*O*r1+dot(g,qq))
        step=-2*b/(curv+np.hypot(curv,2*np.sqrt(s)*b))
        return SimpleNamespace(step=step,b=b,H=newton,G=D,L=curv,s=s)
    return calc
def solve(id):
    a=setup_case(id);data=samples(a);c,G,b,H=geometry(a,data)
    out={};sv={}
    designs={k:(k,['G'],4.5) for k in ['P30','P05','P15','P50']}
    for x in ['R','R95','R12','G13']:
        designs['swap'+x]=('P30',[x],4.5)
        designs['add'+x]=('P30',['G',x],4.5)
    designs.update(wide=('P30',['G'],5.6),mix=('P30',['G','R','GR'],4.5),
        coupled=('P30',['G','R','GR','GP','RP'],4.5),GP=('P30',['G','GP'],4.5),
        big=('P30',['G','R','GR','GP','RP'],5.6),smooth=('P30',['G','G13','GP','G13P'],4.5))
    for name,(key,glist,cut) in designs.items():
        v,d=project(a,c,G,b,key,glist,cut)
        f=path(a,data,c,v,d)
        # Independent numerical minimum is a check of the scalar derivation.
        sol=minimize_scalar(f,method='bounded',bounds=(-.4,1.35),options={'xatol':1.e-7})
        t=sol.x;score,ess=f(t,'test')
        sv[name]=score
        z=f(0.,'der');sec=f(z.step,'der')
        pred=dict(kinetic=-z.b/z.G,newton=-z.b/z.H,ritz=z.step,twice=z.step+sec.step,
                  secondNewton=z.step-sec.b/sec.H,gram=-d@(b+G@(v-a.t))/(d@G@d),
                  full=-d@(b+H@(v-a.t))/(d@H@d),fixed=.58)
        # Check analytic derivatives on the nonstationary point and at the old-wavefunction reference.
        dt=.0003
        fd=abs((f(dt)-f(-dt))/(4*dt)-z.b)
        fh=abs((f(dt)+f(-dt)-2*f(0))/(2*dt*dt)-z.H)
        assert fd<.001 and fh<.004,(fd,fh)
        solns={}
        for n,q in pred.items():
            if abs(q)<2.:
                u,eff=f(q,'test');solns[n]=dict(t=q,trainLoss=f(q)-sol.fun,loss=err(score-u),ess=eff)
            else:solns[n]=dict(t=q)
        row=v+d*t;h=H[np.ix_(np.r_[:31,a.idx[key],a.col:a.col+a.l],np.r_[:31,a.idx[key],a.col:a.col+a.l])]
        out[name]=dict(opt=t,t=row,offset=a.offset+c@(a.t-row),shape=key,gain=err(score),ess=ess,
              extra=err(score-sv['P30']),fit=-sol.fun,methods=solns,fd=fd,fdH=fh,
              H0=z.H,G0=z.G,L0=z.L,oldRayleigh=d@H@d,oldKinetic=d@G@d,neg=int((np.linalg.eigvalsh(h)<0).sum()))
        if name in ['P05','P30','P50']:
            expected=get('path'+id)[name];assert abs(t-expected['opt'])<5e-5,(t,expected['opt'])
        print(id,name,'opt,ritz,newton,x2 gain extra SE',np.round([t,pred['ritz'],pred['newton'],pred['secondNewton'],score[0],*out[name]['extra']],5),flush=True)
    write('fit'+id,out)
if __name__=='__main__':
    for id in sys.argv[1:]:solve(id)
