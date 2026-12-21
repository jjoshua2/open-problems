"""Predicting a sign change on a common nodal surface. A vs B with charge and BF held fixed."""
from stationary import *
from itertools import product
def radial(key):
    r=30.;b=combo(key*3);c=b[40]/r
    p=(b[:8]-b[8:16])*.5*r**np.r_[3,5:12]
    return c,np.insert(p,1,(3*c*c*p[0]+r/3)/c**3)
def profile():
    x=np.arange(1,90001)/10000
    def y(c,w):
        f=np.polynomial.Polynomial(w)*np.polynomial.Polynomial([-c,1])**3
        return f.deriv()(np.minimum(x,c))
    df=y(pt.C,pt.W);du=y(*radial('B'))-y(*radial('A'))
    def proj(w):
        return dict(t=(w*df)@du/((w*df)@df),r2=((w*df)@du)**2/(((w*df)@df)*((w*du)@du)))
    return {str(a):proj(x*(x>=a)) for a in (0,.5,1,1.25,1.5)}
def rotation(tag):
    E,f,Q,C,g,x,n,r=load_bank(tag)
    def field(c,w):
        a=np.empty((len(x),1+2*n));w=np.ascontiguousarray(w)
        lib.basis(n,len(x),c,x.ctypes.data,w.ctypes.data,a.ctypes.data)
        return a
    U=field(*radial('B'))-field(*radial('A'))
    K=5e5/n/r**2
    cross=K*(U[:,1:]*g).sum(1).reshape(E.shape)
    norm=K*(U[:,1:]**2).sum(1).reshape(E.shape)
    u=U[:,0].reshape(E.shape)
    F=f-f.mean();X=u-u.mean()
    a=cov(F,E);b=cov(X,E)
    H=avg(Q)+2*(cov(E,F*F)-2*avg(F)*a)
    J=avg(cross)+2*(cov(E,F*X)-avg(X)*a-avg(F)*b)
    P=avg(cross)/avg(Q);sign=1 if tag[-1]=='A' else -1
    # Reweighted B or A score at t=0 using only this source bank.
    w=np.exp(2*sign*X);Z=avg(w)
    def wc(v):return avg(w*v*F)/Z-avg(w*v)*avg(w*F)/Z**2
    mg=wc(E)+wc(norm)+sign*avg(w*cross)/Z
    return dict(metric=jk(P),hess=jk(J/H),predictedDelta=jk(-J/H),alignment=jk(avg(cross)**2/(avg(norm)*avg(Q))),
                shapeStd=np.std(X),residualStd=np.std(X-P[0]*F),predictedG=jk(mg),oldG=jk(a),sampleDrift=jk(wc(E)-a),
                square=jk(wc(norm)),explicit=jk(sign*avg(w*cross)/Z),ess=w.mean()**2/(w*w).mean())
def run():
    tags=[''.join(k) for k in product('AB',repeat=3)]
    d=json.loads((dest/'response.json').read_text())
    table={t:rotation(t) for t in tags}
    def contrast(signs):
        y=np.array([d[t]['root'] for t in tags])
        w=np.array(signs,dtype=float)
        return [(w@y[:,0])/4,np.linalg.norm(w*y[:,1])/4]
    effects={label:contrast([1 if t[i]=='B' else -1 for t in tags]) for i,label in enumerate(['charge','bf','spin'])}
    for t,v in table.items():print(t,np.round([v[k][0] for k in ('metric','hess','alignment','oldG','predictedG','sampleDrift','square','explicit')]+[v['ess']],4),flush=True)
    print(effects,profile())
    (dest/'swap.json').write_text(json.dumps(dict(analytic=profile(),shift=effects,table=table),indent=1))
if __name__=='__main__':run()
