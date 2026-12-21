"""Schur projection of triple gains after removing the competing radial pair basis."""
from screen import *
from scipy.optimize import minimize_scalar
def direction(z):
    v=np.zeros(50)
    v[20:23]=[(.42-z)**2,2*(.42-z),1.]
    return v
def test_basis(m,U):
    b,G,c,C=m;A=U.T@G@U;d=U.T@b
    u=-fit(A,d,.006);t=U@u
    return -(2*t@b+t@G@t),t,u
def compressed(tag):
    a=load(tag);m=moments(split(a));b,G,c,C=m
    pair=np.eye(50)[:,:10]
    def given(z):return test_basis(m,np.c_[pair,direction(z)])
    # Include the limiting constant case and search the full projective line via angle.
    def radial(x):
        u=np.cos(x);v=np.sin(x);z=np.zeros(50);z[20:23]=[u*u,2*u*v,v*v]
        return test_basis(m,np.c_[pair,z])
    x=np.linspace(0,np.pi,129);x=x[np.argmax([radial(u)[0] for u in x])]
    t=minimize_scalar(lambda y:-radial(y)[0],bounds=(x-.03,x+.03),method='bounded')
    z=.42-1/np.tan(t.x)
    d=dict(optimum=z)
    for name,(score,v,u) in dict(pair=test_basis(m,pair),half=given(.5),thirds=given(2/3),one=given(1.),opt=given(z),charge=test_basis(m,np.eye(50)[:,list(range(10))+[20,21,22]]),dipole=test_basis(m,np.eye(50)[:,channels()['dipole']])).items():
        a1=evaluate(split(a,False),v,c)
        d[name]=dict(estimate=score,weights=u.tolist(),**a1)
    print(tag,'opt',round(z,3),*(round(d[k]['gain'][0],2) for k in list(d)[1:]),'coeff',np.round(d['opt']['weights'][-1],2),flush=True)
    dump('compact'+tag,d)
if __name__=='__main__':
    for tag in sys.argv[1:]:compressed(tag)
