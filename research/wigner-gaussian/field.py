"""Check quotient differentiation on distorted, crowded and wrapped geometries."""
import numpy as np
from stress import grid, A, a


def cutoff(s):
    # C1 test profile with plateau. Enough for the first derivative check.
    u = np.clip((np.abs(s-1)-.01)/.08,0,1)
    return 1-u*u*(3-2*u), -6*u*(1-u)*np.sign(s-1)/.08


def evaluate(box,sites):
    n = len(sites)
    offdiag = ~np.eye(n,dtype=bool)
    delta = (sites[:,None,:]-sites[None,:,:])[offdiag].reshape(n,n-1,2)
    x = (delta[:,:,None,:]+grid(2)@box).reshape(n,-1,2)
    s = np.sum(x*x,axis=-1)/a**2
    c,dc = cutoff(s)
    f,df = (s-1)*c, c+(s-1)*dc
    denom = 1+c.sum(axis=1)
    B = (x*f[:,:,None]).sum(axis=1)/denom[:,None]
    grad = (2/a**2)*(x*dc[:,:,None]).sum(axis=1)
    div = ((2*f+2*s*df).sum(axis=1)-(B*grad).sum(axis=1))/denom
    assert np.all((B*B).sum(axis=1) <= (1.1*a*a)*((s-1)**2*c).sum(axis=1) + 1e-15)
    return B,div


def test(label,box,x):
    B,div = evaluate(box,x)
    fd = np.zeros(len(x))
    for i in range(len(x)):
        for j in range(2):
            d = np.zeros_like(x)
            d[i,j] = 1.e-6
            plus = evaluate(box,x+d)[0]
            minus = evaluate(box,x-d)[0]
            fd[i] += (plus[i,j]-minus[i,j])/(2*d[i,j])
    err = np.max(abs(div-fd))
    assert err < 2.e-7
    shifted = x.copy()
    shifted[0] += box[0]-box[1]
    B2,d2 = evaluate(box,shifted)
    assert np.max(abs(B-B2))<2e-12 and np.max(abs(d2-div))<2e-12
    print("%s: divergence mean %.7f, max derivative error %.2g" % (label,np.mean(div),err))
    return div


if __name__ == "__main__":
    assert __debug__
    x = np.array([(i,j) for i in range(4) for j in range(4)])@A
    box = 4*A
    assert np.max(abs(test("ideal",box,x)-12/7))<1e-12
    x[5] += [.026,.013]
    test("in cutoff",box,x)
    x[6] = x[5]
    x[7] = x[5]+[0,.00005]
    test("collision and close pair",box,x)
    test("coincident",box,np.zeros_like(x))
