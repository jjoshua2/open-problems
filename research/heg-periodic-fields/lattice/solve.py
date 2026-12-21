"""Periodic fermions. Project harmonic and cubic response, then optimize on fresh VMC chains."""
from matched import *
from itertools import product
native=ct.CDLL('./lattice/fermion.so')
fn=native.fermion;fn.argtypes=[I,I,D,V,V,I,I,I,I,I,D,V,V,V];fn.restype=None
cache=Path('../banks')
def stat(v):
    m=v.reshape(len(v),-1).mean(1)
    return [m.mean(),m.std(ddof=1)/np.sqrt(len(m))]
def delta(v):
    m,s=stat(v);return m/max(1e-12,s)
def desc(Y):
    e=Y[:,:,5];x,y=np.split(e,2,axis=1)
    return dict(E=stat(e),std=e.std(),acceptance=Y[:,-1,6].mean(),T=stat(Y[:,:,2]),JF=stat(Y[:,:,3]),balance=stat(Y[:,:,2]-Y[:,:,3]),
        groups=delta(e[::2]-e[1::2]),time=delta(x-y),repeat=np.mean(np.diff(Y[:,:,0],axis=1)==0),
        rhat=np.sqrt(1+(e.mean(1).var(ddof=1)/e.var(1,ddof=1).mean())-1/e.shape[1]))
def fit(G,b,ridge=.002):
    s=np.sqrt(np.diag(G));s[s<1e-12]=1
    return np.linalg.solve(G/np.outer(s,s)+ridge*np.eye(len(s)),b/s)/s
class System:
    def __init__(self,d,r,kind='crystal'):
        self.r,self.d,self.kind=r,d,kind
        self.m=3 if d==3 else 8
        x,self.L,self.T,self.B,self.o=normal(d,self.m)
        self.n=n=len(x);self.h=d*n;self.size=13 if d==3 else 19
        self.recip=2*np.pi*np.linalg.inv(self.L.T)
        # Néel BCC and alternating rows in the triangular cell.
        if d==2:
            key=np.rint(x@np.linalg.inv(self.L)*8).astype(int)
            idx=np.argsort(key[:,0]%2,kind='stable')
            self.T=np.ascontiguousarray(self.T[idx][:,idx]);self.B=self.B.reshape(n,d,-1)[idx].reshape(n*d,-1)
            x=x[idx]
        self.x=x.copy();self.site=self.x.copy()
        if kind=='fluid':
            assert d==2
            q=np.array(list(product(range(7),range(-6,7))))+[.5,0]
            v=q@self.recip;idx=np.argsort(np.round((v*v).sum(1),10),kind='stable')
            self.site=v[idx[:n//4]].copy()
        self.tag=kind+str(n)+'_'+str(r)
    def evaluate(self,p,x,features=False):
        n=self.n;h=self.h
        x=np.ascontiguousarray(x.reshape(-1,h),float);p=np.ascontiguousarray(p,float)
        assert p.shape==(self.size,)
        y=np.empty((len(x),h+3))
        f=np.empty((len(x),self.size,h+1)) if features else None
        fn(self.d,n,self.r,p.ctypes.data,self.site.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,y.ctypes.data,f.ctypes.data if features else None)
        return y,f
    def draw(self,p,seed,chains=12,burn=750,count=240,thin=4):
        n,d,h=self.n,self.d,self.h
        p=np.ascontiguousarray(p,float);assert p.shape==(self.size,)
        rng=np.random.default_rng(seed)
        Z=rng.normal(size=(chains,h-d))@(self.B/np.sqrt(2*self.o*np.sqrt(self.r))).T
        x=self.x.ravel()+Z
        if self.kind=='fluid':
            x[1::2]=(rng.uniform(-.5,.5,(chains//2,n,d))@self.L).reshape(chains//2,h)
        else:x[1::2]=self.x.ravel()+.095*rng.normal(size=x[1::2].shape)
        y=np.empty((chains,count,h+7));step=(.136 if d==3 else .203)*(90/self.r if d==3 else 30/self.r)**.24
        if self.kind=='fluid':step*=.91
        fn(d,n,self.r,p.ctypes.data,self.site.ctypes.data,seed,chains,burn,count,thin,step,x.ctypes.data,y.ctypes.data,None)
        assert np.isfinite(y).all()
        return y
    def projection(self,count=1536):
        r,d,n=self.r,self.d,self.n
        z=np.random.default_rng(36200000+n).normal(size=(count,self.h-d))
        U=z@(self.B/np.sqrt(2*np.sqrt(r)*self.o)).T
        target=-(z@((self.B*np.sqrt(self.o*np.sqrt(r)/2)).T))
        F=(self.B*np.exp(-.47*self.o))@self.B.T
        Z=cubic(d,self.T,U@F);g3=-4/3*np.sqrt(r)*Z[:,1:]@F
        p=np.zeros(self.size);p[0]=np.sqrt(r)*.5
        X=self.x.ravel()[None]+U
        ref=self if self.kind=="crystal" else System(d,r,"crystal")
        y,f=ref.evaluate(p,X,True)
        assert np.all(y[:,2]!=0)
        # Use independent Gaussian orbital gradients for the leading lattice projection.
        G=f[:,:,1:];G[:,0]=-U
        # Subtract only the known cusp gradient (remove det gradient using analytic zero-cusp limit).
        # Evaluate the cusp term from distances to avoid assigning a particle to an orbital.
        gc=np.zeros_like(U).reshape(count,n,d)
        for i in range(n):
            v=X.reshape(count,n,d)[:,i,None,:]-X.reshape(count,n,d)
            t=v@np.linalg.inv(self.L);v=(t-np.rint(t))@self.L
            a=np.linalg.norm(v,axis=2);a[:,i]=10.
            c=(r/(d+np.where((i<n//2)==(np.arange(n)<n//2),1.,-1.)))
            gc[:,i]=np.sum(v*((c/a)*np.maximum(1-a/1.3,0.)**5)[:,:,None],axis=1)
        A=G.transpose(0,2,1).reshape(-1,self.size);cov=A.T@A
        ans={}
        for name,goal in [('bare',target),('cubic',target+g3)]:
            b=(goal-gc.reshape(count,-1)).ravel();q=fit(cov,A.T@b,.002)
            ans[name]=dict(params=q.tolist(),residual=np.linalg.norm(A@q-b)**2/np.linalg.norm(goal)**2)
        return ans
    def update(self,p,y,rate=.8,ridge=.006):
        E=y[:,:,5].ravel();n=self.n;r=self.r
        x=y[:,:,7:].reshape(len(E),self.h);a=[];K=5e5/n/r**2;G=0.
        for i in range(0,len(x),256):
            t,f=self.evaluate(p,x[i:i+256],True)
            np.testing.assert_allclose(t[:,0],y[:,:,0].ravel()[i:i+256],atol=1e-7,rtol=0)
            g=f[:,:,1:];G+=(g@g.transpose(0,2,1)).sum(0)
            a.append(f[:,:,0].copy())
        a=np.vstack(a);a-=a.mean(0);G*=K/len(E)
        b=a.T@(E-E.mean())/len(E);u=-fit(G,b,ridge)
        if self.kind=='fluid':u[0]=0.
        weight=rate*min(1.,1.2/max(.001,np.std(a@u)))
        if self.kind=='crystal' and u[0]<0:weight=min(weight,(p[0]-.8)/-u[0])
        return p+weight*u,dict(forecast=-b@u,step=u.tolist(),weight=weight,sigma=np.std(a@u))
    def peaks(self,Y):
        if self.d==3:
            h=np.array([v for v in product([-1,0,1],repeat=3) if v>(0,0,0) and sum(t*t for t in v)==2])*3
            s=3*np.eye(3)
        else:h=np.array([[8,0],[0,8],[8,8]]);s=np.array([[4,0]])
        x=Y[:,:,7:].reshape(*Y.shape[:2],self.n,self.d)
        result={}
        for name,v,sg in [('charge',h,1),('spin',s,-1)]:
            a=np.exp(1j*(x@(v@self.recip).T))
            b=a[:,:,:self.n//2].sum(2)+sg*a[:,:,self.n//2:].sum(2)
            result[name]=stat((abs(b)**2/self.n).mean(2))
        return result
def main(t):
    kind,d,r=t.split('_');d=int(d);r=int(r);s=System(d,r,kind)
    record={};seed=43000000+d*1000000+1000*r+(900000 if kind=='fluid' else 0)
    record['projection']=s.projection()
    p=np.array(record['projection']['cubic']['params'])
    if kind=='fluid':p[0]=0.
    save=dest/(s.tag+'.json');record['steps']=[]
    print(s.tag,'initial',np.round(p,4),flush=True)
    train=12 if kind=='fluid' else 6
    for j in range(train+1):
        q=seed+j*100
        if j<train:y=s.draw(p,q)
        else:y=s.draw(p,q,20,2500,768,6)
        row=dict(params=p.tolist(),seed=q,stats=desc(y),peaks=s.peaks(y))
        if j<train:p,row['solve']=s.update(p,y,.8 if j<train-2 else .5)
        else:np.save(cache/s.tag,y)
        record['steps'].append(row);save.write_text(json.dumps(record,indent=1))
        print(s.tag,j,np.round(row['stats']['E'],3),round(row['stats']['std'],2),round(row['stats']['acceptance'],2),round(row['peaks']['charge'][0],2),round(p[0],4),flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:main(tag)
