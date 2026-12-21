"""Standalone, balanced 2D. Functions take rs-scaled coordinates and energies in microHartree per electron."""
import numpy as np

C = 4.518888386354951
W = np.array([-0.0008341061894849704,-0.0005537464868596463,-0.0009431565703354669,
              0.004229956737104685,-0.004365055569582557,0.0022187051560497335,
              -0.0006209170591871693,9.167756672418484e-05,-5.582290589679862e-06])

def patch(parameters,rs,t):
    """Patch the original polynomial. In a shadow model this acts at recovered positions."""
    if not np.isclose(float(parameters['cutoff'])/rs,C,rtol=0,atol=1e-10):
        raise ValueError('Other cutoff. Add t*feature at physical positions separately.')
    out=dict(parameters)
    shift=t*np.delete(W,1)/float(rs)**np.r_[3,5:12]
    for name,s in [('u_par',1),('u_anti',-1)]:
        a=np.asarray(parameters[name])
        if a.shape!=(8,):raise ValueError('Expected 8 polynomial parameters per spin channel')
        out[name]=a+s*shift
    return out

def feature(xp,x):
    """Scalar F for one (N,2) configuration in rs units. Use with NumPy or JAX x64."""
    n,d=x.shape
    if d!=2 or n%2 or n<26:raise ValueError('Expected balanced square with at least 26 electrons')
    i,j=np.triu_indices(n,1)
    L=(np.pi*n)**.5
    a=x[i]-x[j];a=a-L*xp.round(a/L)
    rr=(a*a).sum(1)
    r=xp.where(rr>0,xp.sqrt(xp.where(rr>0,rr,1.)),0.)
    z=W[-1]
    for w in W[-2::-1]:z=z*r+w
    spin=xp.asarray(np.where((i<n//2)==(j<n//2),1.,-1.))
    return (spin*xp.minimum(r-C,0.)**3*z).sum()

def refit(E,F,Q,cross=0.):
    """Use training chains only. Q=5e5/(N rs^2)*|grad F|^2. For actual local energies cross=0.
    With IBP parent U use E=E_bare+K*|grad U|^2 and cross=K grad U dot grad F.
    Differentiate through any coordinate recoveries. All gradients are with respect to physical
    positions divided by rs. Returns the local quadratic step, with no trust region.
    """
    f=np.asarray(F)-np.mean(F);e=np.asarray(E)-np.mean(E)
    b=np.mean(e*f+cross)
    m=np.mean(Q+2*e*f**2+4*cross*f)
    if not m>0:raise ValueError('Nonpositive curvature. Evaluate bounded steps directly.')
    return -b/m

def tilt(E,F,Q,t,cross=0.):
    """One paired mean gain and the fraction of effective weights, assuming equal parent weights."""
    logw=2*t*np.asarray(F);w=np.exp(logw-np.max(logw))
    return np.mean(E)-np.sum(w*(E+2*t*cross+t*t*Q))/np.sum(w), w.mean()**2/np.mean(w*w)

def gate3(xp,v):
    h=1/xp.sqrt(1+v*v);u=v*h
    return xp.arcsinh(v)+u**3*(1/6+u*u*(7/40+19*u*u/112))
