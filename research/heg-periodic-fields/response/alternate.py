"""Alternate signed linear-method orbital steps and residual amplitude solves."""
from engine import *
from scipy.linalg import eigh
def directions(m,p):
    if m.crystal:
        u=np.zeros_like(p);u[0]=.03;return np.array([u])
    tri=m.key=='twist';off=len(p)-16 if tri else 16
    R=m.s.site[32] if tri else p[40]/m.r
    A=np.zeros((6,len(p)))
    # C2 cutoff (1-z)^3. The extra radial displacement has zero first derivative at contact.
    for i in range(2):
        for j,g in enumerate(([1,3],[0,0,6],[0,0,0,16])):
            k=off+8*i
            A[3*i+j,k:k+len(g)]=-.05*np.array(g)/(R*(1 if tri else m.r))**(3+np.arange(len(g)))
    if m.d==3:
        u=np.zeros((2,len(p)));u[0,67]=u[1,68]=.004
        A=np.r_[A,u]
    return A
def rel(m,p,y):
    l,s,e=m.evalenergy(p,y)
    return s*y[:,:,1]*np.exp(l-y[:,:,0]),e
def pair(m,p,y):
    u,e=rel(m,p,y);w=u*u
    a=leave(y[:,:,5])-leave(w*e)/leave(w)
    return dict(gain=err(a),ess=w.mean()**2/(w*w).mean(),peak=w.max()/w.mean(),sign=np.mean(u<0))
def orbital(m,p,y):
    A=directions(m,p);base=y[:,:,5];mu=base.mean();v=[];h=[];delta=.0004
    for a in A:
        u,E=rel(m,p+delta*a,y);w,F=rel(m,p-delta*a,y)
        v.append(((u-w)/2/delta).ravel())
        h.append(((u*(E-mu)-w*(F-mu))/2/delta).ravel())
    v=np.stack(v,1);h=np.stack(h,1)
    h-=(base.ravel()-mu)[:,None]*v.mean(0);v-=v.mean(0)
    S=v.T@v/len(v);M=v.T@h/len(v);M=(M+M.T)/2
    b=v.T@(base.ravel()-mu)/len(v)
    sd=np.sqrt(S.diagonal());e=np.linalg.eigvalsh(M/np.outer(sd,sd))
    floor=.018*np.median(abs(M.diagonal())/sd**2)
    ridge=max(floor,floor-e.min())
    H=M+np.diag(ridge*sd**2)
    w,u=eigh(np.block([[np.zeros((1,1)),b[None]],[b[:,None],H]]),np.block([[np.ones((1,1)),np.zeros((1,len(b)))],[np.zeros((len(b),1)),S]]))
    t=u[1:,0]/u[0,0];t*=min(.95,.24/max(.00001,np.sqrt(t@S@t)),3./max(1.e-8,max(abs(t))))
    return p+t@A,dict(coeff=t.tolist(),forecast=-w[0],ridge=ridge,norm=np.sqrt(t@S@t),eig=e.tolist(),gradient=b.tolist())
def amplitude(m,p,y,rate=.75):
    # Use a freshly recomputed local energy and distribution for the updated nodes.
    u,E=rel(m,p,y);W=u*u;W/=W.sum()
    _,f,q=feature(y,m.r,np.r_[:10,20:40])
    c=(W[:,:,None]*f).sum((0,1));F=f-c;d=p[m.base:m.base+31];v=f@d[:30]+d[30]
    _,s=gate(v)
    # Use the ungated Dirichlet metric as a preconditioner for the exact gated gradient.
    b=((W*s*(E-(W*E).sum()))[:,:,None]*F).sum((0,1))
    G=np.einsum('ij,ijab->ab',W,q)
    step=-fit(G,b,.012)
    step*=min(rate,.23/max(1.e-6,np.std(F@step)))
    t=p.copy();t[m.base:m.base+31]+=np.r_[step,-c@step]
    return t,dict(norm=np.std(F@step),forecast=-2*b@step-step@G@step,ess=1/(W.size*(W*W).sum()),peak=W.max()*W.size)
def train(tag,r,start,loops=3):
    m=Trial(tag,r);p=m.p;y=bank('q'+tag);record=[]
    for j in range(loops):
        seed=start+j*100;tr=y[:len(y)*3//4];test=y[len(tr):]
        stride=max(1,round(tr.shape[0]*tr.shape[1]/(1500 if m.n>70 else 2400)))
        t,v=orbital(m,p,tr[:,::stride])
        v['validation']=pair(m,t,test)
        w,amp=amplitude(m,t,tr)
        amp['validation']=pair(m,w,test)
        # Same prespecified damping and iteration count regardless of held-out score.
        z=dict(orbital=v,amp=amp,nodalParams=t.tolist())
        print(tag,j,'node',np.round(v['validation']['gain'],3),v['validation']['ess'],'combined',np.round(amp['validation']['gain'],3),amp['validation']['ess'],flush=True)
        spec=(12,368,1400,5) if j<loops-1 else (20,896,3400,6)
        Y=m.draw(w,seed,*spec);z.update(m.details(w,Y,seed));z['spec']=spec
        z['reverse']=pair(m,p,Y)
        print(tag,j,'direct',np.round(z['stats']['E'],3),'reverse',np.round(z['reverse']['gain'],3),'flags',np.round([z['stats']['groups'],z['stats']['time']],2),flush=True)
        record.append(z);dump('alt'+tag,record)
        np.save(cache/('alt'+str(j)+tag),Y);p=w;y=Y
if __name__=='__main__':
    for k,arg in enumerate(sys.argv[1:]):
        tag,r=arg.split(':');train(tag,int(r),92000000+1000*k)
