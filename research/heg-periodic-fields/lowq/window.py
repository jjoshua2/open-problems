"""Use whole chains as independent blocks. Connected variance and disjoint-bond control."""
from order import *
def stat(v):return np.stack([v.mean(0),v.std(0,ddof=1)/np.sqrt(len(v))],-1)
def jack(v):
    u=v.mean(1)
    return np.concatenate([u.mean(0,keepdims=True),(u.sum(0)-u)/(len(u)-1)])
def est(z):
    return np.stack([z[0],z[1:].std(0)*np.sqrt(len(z)-2)],-1)
def check(v):
    l,r=np.split(v,2,axis=1)
    a,b=stat((v[::2]-v[1::2]).mean(1)),stat((l-r).mean(1))
    return np.array([a[0]/a[1],b[0]/b[1]])
def load_series(tag,n):
    z=np.load(cache/('omega'+tag+'.npz'))
    L=z['spin'][:,:,:5].sum(2);C=z['charge'][:,:,:5].sum(2)
    H=z['spin'][:,:,5:].sum(2)
    # Raw moments on the actual determinant. No cross-twist mixture in the variance.
    s=jack(L);c=jack(C);m=n//2
    chi=n*(jack(abs(L)**2)-abs(s)**2)
    disconnected=(1-4/n)*abs(s)**2+abs(c+s)**2/(4*m*(m-1))+abs(c-s)**2/(4*m*m)
    dis=n*(jack(z['dis'])-disconnected)
    h=jack(H)
    if n==64:
        with np.load(cache/('form'+tag[1:]+'.npz')) as f:w=f['even'][:,:,0]*f['odd'][:,:,0]
        power=jack(L.imag*w);high=jack(H.imag*w)
    else:power=s.imag;high=h.imag
    rec=dict(chi=chi,disjoint=dis,low=power,high=high,lowRe=s.real,highRe=h.real)
    obs=dict(chi=n*abs(L-s[0])**2,low=L.imag,high=H.imag,lowRe=L.real,highRe=H.real,disjoint=n*z['dis'])
    for code in ['sb','cb']:
        for i,label in enumerate(['first','under1','mid','upper','tri']):
            u=z[code][:,:,i];rec[code+label]=jack(u);obs[code+label]=u
    return rec,{k:check(v) for k,v in obs.items()},z['S'],z['C']
def summarize(n,dens):
    B,g,q,v,*_=basis(n)
    F=[occ64()] if n==64 else [fc.occupy(t) for t in fc.twists]
    W=fc.basis(q,v)[:,:5];lo=q<3;W=W[lo]
    ref=[];s0=[]
    for k in F:
        cf,f=covariance(k,g[lo],g[lo])
        s0.append(f)
        ref.append(dict(chi=n*(v[lo].conj()@cf@v[lo]).real,low=((f-1)@v[lo]).imag,first=f[abs(q[lo]-q.min())<1.e-7].mean()))
    out=dict(ref=ref,rows={},minq=q.min());s0=np.array(s0)
    msk=np.array([(q[lo]>=i)&(q[lo]<j) for i,j in zip(spin.bins[:5],spin.bins[1:6])])
    xfree=(s0[0]-1 if n==64 else s0[1]-s0[0])@W
    for r in dens:
        tags=['fF'+str(r)] if n==64 else [('tri128_' if r==0 else 'sw128_' if r==-1 else 'dens128_'+str(r)+'_')+str(i) for i in [0,1]]
        series=[load_series(tag,n) for tag in tags]
        means=[x[0] for x in series];t=np.mean([x[2] for x in series],axis=0)[:,lo]
        R=jack((t@msk.T)[:,None,:])/(msk@s0.mean(0))
        p=(R**3)@xfree
        row={k:np.mean([a[k] for a in means],0) for k in means[0]}
        if n==128:
            for h in ('low','high','lowRe','highRe'):row[h]=means[1][h]-means[0][h]
        row['cubic']=p.imag;row['residual']=row['low']-p.imag
        if n==128:row['realResidual']=row['lowRe']-p.real
        row['amp']=row['low']/xfree.sum().imag
        checks={tag:x[1] for tag,x in zip(tags,series)}
        # Twist mean leaves chi and the disjoint statistic centered within each twist.
        out['rows'][str(r)]=dict(stats={k:est(u) for k,u in row.items()},splits=checks,
            individual=[{k:est(u) for k,u in a.items()} for a in means],R=est(R),angularFree=spin.parts(xfree))
        print(n,r,[(k,np.round(est(row[k]),5).tolist()) for k in ['sbfirst','low','high','residual','chi','disjoint','cbtri']],flush=True)
    if set([30,31,32,33]).issubset(dens):
        out['curvature']={}
        for nm,wt in [('middle',[-.5,.5,.5,-.5]),('peak32',[0,-.5,1,-.5]),('slope',[-1,0,0,1])]:
            s=[out['rows'][str(r)]['stats'] for r in range(30,34)]
            def contrast(k):
                t,e=np.array([z[k] for z in s]).T
                return [t@wt,np.linalg.norm(e*wt)]
            out['curvature'][nm]={k:contrast(k) for k in s[0]}
    write('window'+str(n),out)
if __name__=='__main__':
    summarize(64,[30,31,32,33])
    summarize(128,[0,-1,30,31,32,33])
