import numpy as np, ctypes as ct, itertools
lib = ct.CDLL('/workspace/x_sc7_3d/ciev.so')
lib.evalci.argtypes = [ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_int, ct.c_void_p, ct.c_double, ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_void_p, ct.c_void_p]
N = 7
def box(rs):
    L = rs * (4*np.pi*N/3)**(1/3); return L, 2*np.pi/L
def ewald_pair(D, L, al=None, mmax=60):
    from scipy.special import erfc
    al = al or 6.0 / L; k = 2*np.pi/L
    D = D.reshape(-1, 3); V = np.full(len(D), -np.pi/al**2/L**3)
    for a in itertools.product((-1, 0, 1), repeat=3):
        q = np.sqrt(((D + L*np.array(a))**2).sum(1)); V += erfc(al*q)/np.where(q > 0, q, 1)
    n = int(np.sqrt(mmax)); w = np.array([w for w in itertools.product(range(-n, n+1), repeat=3) if w > (0,0,0) and sum(b*b for b in w) <= mmax])
    q2 = k*k*(w**2).sum(1)
    V += np.cos(k*D @ w.T) @ (8*np.pi/L**3*np.exp(-q2/4/al**2)/q2)
    return V
def madelung(L, mmax=60):
    from scipy.special import erfc
    al = 6.0/L; k = 2*np.pi/L
    v = -al/np.sqrt(np.pi) - np.pi/al**2/L**3/2
    for a in itertools.product((-1, 0, 1), repeat=3):
        if any(a): q = L*np.sqrt(sum(b*b for b in a)); v += .5*erfc(al*q)/q
    n = int(np.sqrt(mmax)); w = np.array([w for w in itertools.product(range(-n, n+1), repeat=3) if w > (0,0,0) and sum(b*b for b in w) <= mmax])
    q2 = k*k*(w**2).sum(1); return v + (4*np.pi/L**3*np.exp(-q2/4/al**2)/q2).sum()
def potential(x, L):
    """x (m,7,3) -> total potential energy incl. Madelung"""
    m = len(x); iu = np.triu_indices(7, 1)
    D = (x[:, :, None] - x[:, None])[:, iu[0], iu[1]].reshape(-1, 3)
    D = D - L*np.round(D/L)
    return ewald_pair(D, L).reshape(m, -1).sum(1) + N*madelung(L)
class CI:
    def __init__(s, K, D, c):
        s.K = np.ascontiguousarray(K, np.int32); s.D = np.ascontiguousarray(D, np.int32); s.c = np.ascontiguousarray(c, float); s.M = len(K)
    def __call__(s, x, G):
        x = np.ascontiguousarray(x, float); m = len(x)
        psi = np.empty(m, complex); g = np.empty((m, 21), complex); lap = np.empty(m, complex)
        lib.evalci(len(s.D), s.D.ctypes.data, s.c.ctypes.data, s.M, s.K.ctypes.data, G, m, x.ctypes.data, psi.ctypes.data, g.ctypes.data, lap.ctypes.data)
        return psi, g.reshape(m, 7, 3), lap
def local(state, x, rs):
    """returns complex local energy, log|psi|, kinetic parts"""
    L, G = box(rs); psi, g, lap = state(x, G)
    Tl = -0.5*lap/psi; Tg = 0.5*(g/psi[:, None, None]**1).reshape(len(x), -1); Tg = 0.5*(np.abs(g/psi[:, None, None])**2).sum((1, 2)) * 0 + 0.5*((g/psi[:, None, None]).real**2 + (g/psi[:, None, None]).imag**2).sum((1, 2))
    V = potential(x, L)
    return Tl + V, np.log(np.abs(psi)), Tg + V, psi
