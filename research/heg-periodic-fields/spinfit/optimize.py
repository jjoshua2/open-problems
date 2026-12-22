"""Exact first derivative of the paired estimator with the old multiplier divided out."""
from commonfit import *
def gate2(w,order):
    if order<0:return w,np.ones_like(w),np.zeros_like(w)
    d=1/np.hypot(1.,w);u=w*d
    v=np.arcsinh(w);h=d;j=-u*d*d
    for i,c in enumerate([1/6,7/40,19/112][:order]):
        k=3+2*i;v+=c*u**k;h+=c*k*u**(k-1)*d**3
        j+=c*k*((k-1)*u**(k-2)*d**6-3*u**k*d**4)
    return v,h,j
class Paired:
    def __init__(self,a,data,c):
        self.a=a;E,f,Q=data;self.c=c;self.shape=E.shape
        self.e=E.ravel();self.f=f.reshape(-1,a.size)-c;self.Q=Q.reshape(-1,a.size,a.size)
        self.w0=c@a.t+a.offset;self.x=self.f@a.t+self.w0
        self.val,self.h,_=gate2(self.x,0);self.q0=self.Q@a.t;self.norm0=self.q0@a.t
        self.g=self.Q.mean(0);self.M=len(self.e)
    def calc(self,t,order=0,shift=0.,detail=False):
        y=self.f@t+self.w0+shift
        v,d,j=gate2(y,order);u=v-self.val;norm=self.Q@t
        q=d[:,None]*norm-self.h[:,None]*self.q0
        kin=d*(q@t)-self.h*(q@self.a.t)
        w=np.exp(2*(u-u.max()));w/=w.mean()
        L=self.e+kin
        def jack(x):return leave(x.reshape(self.shape))
        gain=jack(self.e)-jack(w*L)/jack(w)
        row=dict(gain=err(gain),ess=1/(w@w/len(w)),peak=w.max(),kin=kin@w/len(w),avg=y.mean(),std=u.std())
        if not detail:return gain,row
        # b is half the exact derivative, Q_ij=K grad F_i . grad F_j, q=K grad F . grad u.
        r=w*(L-w@L/len(w))
        b=(self.f.T@(d*r+w*j*(q@t))+q.T@(w*d))/self.M
        return gain,row,b
    def fit(self,start,idx,ridge,order=0,niter=1):
        # Use the old squared gate derivative as a scalar preconditioner. Penalize the total update.
        _,_,b=self.calc(start,order,detail=True)
        G=self.g[np.ix_(idx,idx)]*np.mean(self.h**2);r=np.diag(G)*ridge
        t=start.copy()
        for j in range(niter):
            if j:_,_,b=self.calc(t,order,detail=True)
            s=np.linalg.solve(G+np.diag(r),b[idx]+r*(t-start)[idx])
            t[idx]-=s
        return t
def design(a,key,cut,rho,spin=None,scut=4.5,pc=.012,ps=.012):
    idx=list(range(31))+[a.raw[key]]+list(a.C[a.qs<cut])
    r=[pc]*len(idx);r[31]=ps
    if spin:idx.append(a.raw[spin]);r.append(.05)
    if rho is not None:
        ix=a.S[a.qs<scut];idx.extend(ix);r.extend([rho]*len(ix))
    return np.array(idx),np.array(r)
def switch(a,key):
    z=a.t.copy();z[a.raw[a.ref]]=0;z[a.raw[key]]=a.t[a.raw[a.ref]];return z
def screen(id):
    a=initcase(id);data=dataset(a);h=split(data,0);c=h[1].mean((0,1))
    tr=Paired(a,h,c);va=Paired(a,split(data,1),c);rows={};gains={};vectors={}
    def record(name,t,order=0,shift=0.,ref=None):
        v,row=va.calc(t,order,shift);gains[name]=v;vectors[name]=t
        row.update(offset=tr.w0+shift-c@t,order=order,t=t,train=tr.calc(t,order,shift)[1]['gain'][0])
        if ref:row.update(extra=err(v-gains[ref]),against=ref)
        rows[name]=row
    def run(name,key,cut=4.5,rho=None,scut=4.5,spin=None,pc=.012,ps=.012,ref=None,order=0,niter=1):
        idx,rd=design(a,key,cut,rho,spin,scut,pc,ps)
        t=tr.fit(switch(a,key),idx,rd,order,niter)
        record(name,t,order,ref=ref)
    rng=np.random.default_rng(811);v=rng.normal(size=len(c))/np.sqrt(tr.g.diagonal());v/=np.sqrt(v@tr.g@v)
    z=switch(a,'P30');ep=1.e-4
    fd=(tr.calc(z-ep*v)[0][0]-tr.calc(z+ep*v)[0][0])/(4*ep)
    diff=abs(fd-tr.calc(z,detail=True)[2]@v);assert diff<2.e-5
    def report():
        put('screen'+id,dict(center=c,initialMean=tr.w0,gradientError=diff,rows=rows))
    for key in (['P05','P30','P50','B30','B50'] if a.d==2 else ['D45','D05','D30','D50','D15','P05','P30','P50','B50']):
        t=switch(a,key)
        record('swap'+key,t)
        record('fixed'+key,t,shift=c@(t-a.t))
        t=t.copy();t[a.raw[key]]=.58
        record('raw58'+key,t)
        run(key,key,ref=None if key==a.ref else a.ref)
        run(key+'spin',key,rho=.3,ref=key)
        run(key+'strong',key,rho=5.,ps=.05,ref=key+'spin')
        print(id,key,'swap/fixed/refit/spin/5',np.round([rows[k]['gain'][0] for k in ['swap'+key,'fixed'+key,key,key+'spin',key+'strong']],3),'spin over charge',np.round(rows[key+'spin']['extra'],3),flush=True)
    report()
    key='P30' if a.d==2 else 'D50'
    for rho in (.012,.05,.1,1.,3.,10.):
        run('ridge'+str(rho),key,rho=rho,ref=key+'spin')
    for cut in (1.,1.5,2.,2.8,3.5,4.,5.6):
        run('spinCut'+str(cut),key,rho=.3,scut=cut,ref=key+'spin')
    for spec in ('S05','S30','S50','SD50'):
        run(spec,key,rho=.3,spin=spec,ref=key+'spin')
    for order in (-1,1,2,3):
        run('order'+str(order),key,rho=.3,order=order,ref=key+'spin')
    run('long',key,cut=5.6,rho=.3,scut=5.6,ref=key+'spin')
    run('second',key,rho=.3,niter=2,ref=key+'spin')
    if a.d==3:run('local',key,cut=0.,rho=None,ref=key)
    # Spin-only update with other terms frozen. Same gate. Difference of differences is conditional interaction.
    idx=a.S[a.qs<4.5]
    t=tr.fit(a.t,idx,.3);record('spinOnly',t)
    ix=key+'spin';rows[ix]['interaction']=err(gains[ix]-gains[key]-gains['spinOnly'])
    report()
    print(id,'extra',[(k,np.round(rows[k]['extra'],3).tolist()) for k in rows if k.startswith(('ridge','order','S','long','second'))],flush=True)
if __name__=='__main__':
    for id in sys.argv[1:]:screen(id)
