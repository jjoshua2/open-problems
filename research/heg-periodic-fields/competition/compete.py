"""Matched 8x8 triangular supercell and (1/2,0) twist. Slater pairs of cos and sin."""
from start import *
import time
dst=Path('competition/data')
def save(tag,x):
    (dst/(tag+'.json')).write_text(json.dumps(x,allow_nan=False,indent=1,default=lambda u:u.tolist())+'\n')
def load(tag):return json.loads((dst/(tag+'.json')).read_text())
families=['PM','FM','half','stripe','WCfm','split','nematic','quarter']
lib=ct.CDLL('./competition/tri.so')
lib.fermion.argtypes=fn.argtypes;lib.fermion.restype=None
class Cell:
    def __init__(self,name,r):
        self.name=name;self.r=r;self.K=5e5/(64*r*r)
        self.crystal=cr=name in ['stripe','WCfm']
        mm=Parent(('C' if cr else 'F')+str(r));q=mm.alt
        self.u=u=dict(half=48,quarter=40,FM=64,WCfm=64).get(name,32)
        self.parent=mm
        self.p=p=np.zeros(101);p[:len(q)]=q;p[99]=u;p[100]=4.518888386354951
        self.free=0.
        if cr:self.sites=np.ascontiguousarray(mm.s.site)
        else:
            v=(np.array(list(product(range(9),range(-8,9))))+[.5,0])@mm.s.recip
            ky=v@np.array([.5,np.sqrt(.75)]);d2=(v*v).sum(1)
            ii=np.argsort(np.round(d2,10),kind='stable')
            jj=ii.copy()
            if name=='split':jj[[15,16]]=jj[[16,15]]
            if name=='nematic':
                # Quadrupolar deformation. Hold occupations fixed within each density.
                ii=np.argsort(np.round(d2+.36*(2*ky**2-d2),10),kind='stable')
                jj=ii.copy()
            self.sites=np.ascontiguousarray(np.r_[v[ii[:u//2]],v[jj[:(64-u)//2]]])
            self.free=(self.sites**2).sum()/64
        if name in ['half','quarter','FM','WCfm']:
            # Initialize with spin-independent transferred higher body layers.
            p[24:29]=0;p[32:39]=0;p[47:52]=0;p[55:62]=0;p[65:72]=0
    def call(self,p,x,features=False,spec=None):
        x=np.ascontiguousarray(x.reshape(-1,128),float);p=np.ascontiguousarray(p,float)
        assert len(p)==101 and p[99]==self.u and self.sites.size==(128 if self.crystal else 64)
        seed,count,burn,thin=spec or (0,0,0,0)
        out=np.empty((len(x),count,135) if seed else (len(x),131))
        F=np.empty((len(x),25,129)) if features else None
        lib.fermion(2,64,self.r,p.ctypes.data,self.sites.ctypes.data,seed,len(x),burn,count,thin,.176*(30/self.r)**.24,x.ctypes.data,out.ctypes.data,F.ctypes.data if features else None)
        assert np.isfinite(out).all()
        return out,F
    def draw(self,p,seed,ch,count,burn,thin):
        rng=np.random.default_rng(seed);m=self.parent.s
        x=m.x+.23*rng.normal(size=(ch,64,2))
        if self.crystal:x[1::2]=m.x+.40*rng.normal(size=(ch//2,64,2))
        else:x[1::2]=rng.uniform(-.5,.5,(ch//2,64,2))@m.L
        return self.call(p,x,spec=(seed,count,burn,thin))[0]
    def validate(self):
        m=self.parent;t=bank('f'+m.name)[0,:3,7:]
        q=self.p.copy()
        if self.name in ('PM','stripe'):
            l=m.ev(m.alt,t);w=self.call(q,t)[0]
            match=abs(l-w).max()
            assert match<1.e-6,match
        else:match=None
        q[89:98]=[.22,-.037,.05,.04,.07,-.09,.12,-.055,.009]
        x=t[0].copy();z=self.call(q,x)[0][0]
        def fd(e):
            u=e*np.eye(128);v,w=np.split(self.call(q,np.r_[x+u,x-u])[0],2)
            return np.r_[np.trace(v[:,3:]-w[:,3:]),v[:,0]-w[:,0]]/(2*e)
        dx=abs((4*fd(.00005)-fd(.0001))/3-np.r_[z[1],z[3:]])
        assert dx.max()<5.e-4,dx.max()
        dif=[]
        for i,sg in enumerate([-1,-1,1]):
            v=x.reshape(64,2).copy()
            if i==0:v[[0,1]]=v[[1,0]]
            else:v[0]+=m.s.L[i-1]
            b=self.call(q,v)[0][0]
            dif.append(abs(b[0]-z[0]))
            assert b[2]==z[2]*sg and dif[-1]<1.e-6
        return dict(parent=match,fdGrad=dx[1:].max(),fdLap=dx[0],sym=max(dif))
def fitstep(m,p,y):
    # Exact log-score gradient, Dirichlet step for the amplitude, signed Ritz block for nodes.
    y=y.reshape(-1,135);x=y[:,7:];e=y[:,5];E=e-e.mean();n=len(e)
    z,F=m.call(p,x,True)
    assert np.max(abs(e-(y[:,4]-m.K*(z[:,1]+(z[:,3:]**2).sum(1)))))<1e-4
    # Verify batched feature strides against directional differences, including the last row.
    dx=np.sin(np.arange(25))*.0000005;dp=np.zeros_like(p);dp[1:19]=dx[1:19]
    ids=np.r_[0,2,len(x)-1]
    u=m.call(p+dp,x[ids])[0]-m.call(p-dp,x[ids])[0]
    assert abs(u[:,np.r_[0,3:131]]/2-dx[1:19]@F[ids,1:19]).max()<1.e-8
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
def run(name,r,cycles=2):
    m=Cell(name,r);p=m.p.copy();start=time.time();key=name+str(r);seed=201000000+100000*(r-30)+1000*families.index(name)
    info=m.validate();print(key,'checked',info,flush=True)
    record=dict(check=info,free=m.free,history=[],site=m.sites)
    for j in range(cycles+1):
        spec=[seed+30*j,10,192,1050,5] if j<cycles else [seed+30*j,16,560,2800,6]
        y=m.draw(p,*spec);stats=desc(y)
        a=dict(spec=spec,stats=stats,p=p)
        if j<cycles:
            p,a['step']=fitstep(m,p,y[:,::2])
        else:np.save(cache/('race'+key),y)
        record['history'].append(a)
        save(key,record)
        print(key,j,np.round([*stats['E'],stats['std'],stats['acceptance'],stats['groups'],stats['time'],*stats['balance'],time.time()-start],3),np.round(p[95:98],4),flush=True)
if __name__=='__main__':
    for name in sys.argv[2:] or families:run(name,int(sys.argv[1]))
