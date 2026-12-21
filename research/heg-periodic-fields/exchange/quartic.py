"""Closed-form shape determination after eliminating all radial pair coefficients."""
from compress import *
from numpy.polynomial import Polynomial as Poly
def select(b,G,alpha=.006):
    i=np.r_[0:10,20:23];b=b[i];G=G[np.ix_(i,i)]
    # Ridge belongs to each basis column of the reduced model including its one variable feature.
    A=G[:10,:10]+alpha*np.diag(np.diag(G[:10,:10]));M=G[:10,10:]
    h=b[10:]-M.T@np.linalg.solve(A,b[:10])
    S=(1+alpha)*G[10:,10:]-M.T@np.linalg.solve(A,M)
    x=Poly([0,1]);p=[x*x,2*x,Poly([1])]
    B=sum(f*w for f,w in zip(p,h));Q=sum(p[j]*p[k]*S[j,k] for j in range(3) for k in range(3))
    eq=2*B.deriv()*Q-B*Q.deriv()
    assert abs(eq[5] if len(eq)>5 else 0)<1.e-9
    roots=Poly(eq.coef[:5]).roots()
    opts=[(B(u.real)**2/Q(u.real),u.real,-B(u.real)/Q(u.real)) for u in roots if abs(u.imag)<1e-7]
    score,v,lam=max(opts)
    # Include the pure first field (root at infinity) as a separate direction.
    assert score>=h[0]**2/S[0,0]-1.e-7
    return dict(root=.42-v,strength=lam,coeff=eq.coef[:5].tolist(),gain=score)
if __name__=='__main__':
    table={}
    for tag in sys.argv[1:]:
        a=load(tag);b,G,c,C=moments(split(a));s=select(b,G)
        old=read('compact'+tag)
        z0=old['optimum'];s['previous']=z0
        q=old['opt']['weights']
        def score(t):
            val=test_basis((b,G,c,C),np.c_[np.eye(50)[:,:10],direction(t)])
            return val[0]
        s['delta']=score(s['root'])-score(z0)
        print(tag,round(s['root'],4),round(s['strength'],4),round(s['delta'],5),flush=True)
        table[tag]=s
    dump('quartic',table)
