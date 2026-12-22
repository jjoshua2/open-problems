"""Simultaneous signed-orbital and analytic amplitude Rayleigh-Ritz updates."""
from start import *
def tangent(m,p,y,spacing=.0004):
    A=directions(m,p);base=y[:,:,5];mu=base.mean();v=[];h=[]
    for a in A:
        u,E=rel(m,p+spacing*a,y);w,F=rel(m,p-spacing*a,y)
        v.append(((u-w)/2/spacing).ravel())
        h.append(((u*(E-mu)-w*(F-mu))/2/spacing).ravel())
    v=np.stack(v,1);h=np.stack(h,1)
    h-=(base.ravel()-mu)[:,None]*v.mean(0);v-=v.mean(0)
    return A,v,h
def solve_step(m,p,tr):
    spacing=max(1,round(tr.shape[0]*tr.shape[1]/(1500 if m.n>70 else 2400)))
    y=tr[:,::spacing]
    A,v,h=tangent(m,p,y);n=len(A)
    base=y[:,:,5].ravel();en=base-base.mean();N=len(v)
    S=v.T@v/N;M=v.T@h/N;M=(M+M.T)/2;b=v.T@en/N
    sd=np.sqrt(S.diagonal());e=np.linalg.eigvalsh(M/np.outer(sd,sd))
    floor=.018*np.median(abs(M.diagonal())/sd**2);ridge=max(floor,floor-e.min())
    M+=np.diag(ridge*sd**2)
    # Differentiate the existing gate, including its derivative in the kinetic metric.
    E,f,q=feature(tr,m.r,np.r_[:10,20:40])
    c=f.mean((0,1));F=f-c;co=p[m.base:m.base+31];u=f@co[:30]+co[30]
    a=gate(u)[1];dd=(gate(u+1.e-5)[1]-gate(u-1.e-5)[1])/2.e-5
    F0=F*a[:,:,None];F0-=F0.mean((0,1))
    x=F0.reshape(-1,30);z=(E-E.mean()).ravel();b2=x.T@z/len(x)
    d=dd[:,:,None]*F
    r=q@co[:30]
    G=np.einsum('ij,ijab->ab',a*a,q)
    cross=np.einsum('ija,ijb->ab',r*a[:,:,None],d)
    G=(G+cross+cross.T+np.einsum('ija,ijb->ab',d*((r@co[:30])[:,:,None]),d))/len(x)
    R=x.T@(x*z[:,None])/len(x);G2=G+R
    Y=F0[:,::spacing].reshape(N,30)
    C=h.T@Y/N;S2=x.T@x/len(x);T=v.T@Y/N
    # Exact block elimination of the stabilized tangent quadratic. The overlap is a trust metric.
    G2+=np.diag(np.diag(G)*.012)
    sg=np.sqrt(G.diagonal());ea=np.linalg.eigvalsh(G2/np.outer(sg,sg)).min()
    G2+=np.diag(sg**2*max(.003-ea,0))
    U=np.linalg.solve(G2,C.T);Q=M-C@U
    enew=np.linalg.eigvalsh(Q/np.outer(sd,sd))
    boost=max(0.,floor*.5-enew.min());Q+=np.diag(boost*sd**2)
    M+=np.diag(boost*sd**2)
    eff=b-U.T@b2;tn=-np.linalg.solve(Q,eff);ta=-np.linalg.solve(G2,b2+C.T@tn)
    # Bound both parts together, to retain the cancellation.
    vn=tn@S@tn;va=ta@S2@ta;vt=vn+va+2*tn@T@ta
    eta=min(.88,.24/np.sqrt(max(vn,vt,1.e-12)),.23/np.sqrt(max(va,1.e-12)),3./max(1.e-8,max(abs(tn))))
    def update(t,u):
        w=p+t@A;w[m.base:m.base+31]+=np.r_[u,-u@c];return w
    pred=-eta*(2-eta)*(tn@b+ta@b2)
    corr=np.linalg.eigvals(np.linalg.solve(M,C@U)).real.max()
    # One block Gauss-Seidel pass with precisely the same estimated matrix.
    t=-np.linalg.solve(M,b);w=-np.linalg.solve(G2,b2+C.T@t)
    z=min(.88,.24/np.sqrt(max(t@S@t,t@S@t+w@S2@w+2*t@T@w,1.e-12)),.23/np.sqrt(max(w@S2@w,1.e-12)),3./max(1.e-8,max(abs(t))))
    gap=pred+2*z*(t@b+w@b2)+z*z*(t@M@t+2*t@C@w+w@G2@w)
    info=dict(ridge=ridge,boost=boost,ampMin=ea,coupling2=corr,norms=list(eta*np.sqrt([vn,va,vt])),coeff=(eta*tn).tolist(),scale=eta,forecast=pred,oldGradient=b.tolist(),effectiveGradient=eff.tolist(),gainOverGS=gap,nodes=update(eta*tn,np.zeros(30)).tolist(),gs=update(z*t,z*w).tolist())
    return update(eta*tn,eta*ta),info
def difference(m,y,p,q):
    u,e=rel(m,p,y);v,f=rel(m,q,y)
    return err(leave(u*u*e)/leave(u*u)-leave(v*v*f)/leave(v*v))
def run(id,num,loops=3):
    m=Parent(id);p=m.p.copy();y=bank('q'+id)
    record=[]
    for j in range(loops):
        tick=time.time();cut=len(y)*3//4;tr=y[:cut];test=y[cut:]
        oldlib=m.lib;probe(m)
        w,a=solve_step(m,p,tr)
        a['validation']=pair(m,w,test)
        if j==0:
            alt1=np.array(m.steps[0]['params'])
            a['vsAlt1']=difference(m,test,alt1,w)
            a['vsGS']=difference(m,test,np.array(a['gs']),w)
        m.lib=oldlib
        seed=121000000+num*10000+j*100
        print(id,j,'coupling2',round(a['coupling2'],3),'forecast',round(a['forecast'],3),'valid',np.round(a['validation']['gain'],3),'vsAlt1',a.get('vsAlt1'),'time',time.time()-tick,flush=True)
        spec=[12,368,1400,5] if j<loops-1 else [20,896,3400,6]
        key='j'+str(j)+id;Y=drawsave(m,w,key,seed,spec)
        record.append(dict(params=w.tolist(),info=a,seed=seed,spec=spec))
        store('steps'+id,record);p=w;y=Y
if __name__=='__main__':
    for id in sys.argv[1:]:run(id,['F32','C32','B90','F30','C30','S74','S114','X90'].index(id))
