
import numpy as np, ctypes, struct, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tjref import cluster, load

LIB = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libtjvmc.so"))
LIB.eloc_codes.restype = ctypes.c_double
LIB.eloc_codes.argtypes = [ctypes.POINTER(ctypes.c_int8)]
LIB.logpsi_codes.argtypes = [ctypes.POINTER(ctypes.c_int8), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
LIB.vmc_run.argtypes = [ctypes.c_uint64, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_char_p]

def geometry(Lx, Ly):
    xy = [(x, y) for x in range(Lx) for y in range(Ly)]
    idx = {p: k for k, p in enumerate(xy)}
    bonds = []
    for (x, y) in xy:
        if x + 1 < Lx: bonds.append((idx[(x, y)], idx[(x + 1, y)]))
        if y + 1 < Ly: bonds.append((idx[(x, y)], idx[(x, y + 1)]))
    return xy, bonds

def write_params(path, N, NU, ND, mode, bonds, J=0.4, c1=0.0, c2=0.0, eshift=0.0, ldamp=0.0,
                 OU=None, OD=None, F=None, VHH=None, VSS=None, VHS=None):
    z = lambda a, shape: np.zeros(shape) if a is None else np.asarray(a, dtype=float)
    with open(path, "wb") as f:
        f.write(struct.pack("8i", N, NU, ND, mode, len(bonds), 0, 0, 0))
        for i, j in bonds: f.write(struct.pack("2i", i, j))
        f.write(struct.pack("6d", J, c1, c2, eshift, ldamp, 0.0))
        for a, shp in ((OU, (N, NU)), (OD, (N, ND)), (F, (N, N)), (VHH, (N, N)), (VSS, (N, N)), (VHS, (N, N))):
            f.write(np.ascontiguousarray(z(a, shp), dtype="<f8").tobytes())

def init(path):
    rc = LIB.qmbl_init(path.encode())
    assert rc == 0, rc

def logpsi_codes(s):
    a = np.ascontiguousarray(s, dtype=np.int8)
    lr = ctypes.c_double(); sg = ctypes.c_double()
    LIB.logpsi_codes(a.ctypes.data_as(ctypes.POINTER(ctypes.c_int8)), ctypes.byref(lr), ctypes.byref(sg))
    return lr.value, sg.value

def eloc(s):
    a = np.ascontiguousarray(s, dtype=np.int8)
    return LIB.eloc_codes(a.ctypes.data_as(ctypes.POINTER(ctypes.c_int8)))

def af_orbitals(N, xy, bonds, maf, nocc_up, nocc_dn):
    K = np.zeros((N, N))
    for i, j in bonds: K[i, j] -= 1; K[j, i] -= 1
    stag = np.array([(-1.0) ** (x + y) for x, y in xy])
    _, vu = np.linalg.eigh(K - maf * np.diag(stag))
    _, vd = np.linalg.eigh(K + maf * np.diag(stag))
    return vu[:, :nocc_up], vd[:, :nocc_dn]

def bdg_F(N, xy, bonds, mu=0.0, dx=1.0, dy=-1.0, maf=0.0):
    K = np.zeros((N, N))
    for i, j in bonds: K[i, j] -= 1; K[j, i] -= 1
    stag = np.array([(-1.0) ** (x + y) for x, y in xy])
    D = np.zeros((N, N))
    for i, j in bonds:
        s = dx if xy[i][0] != xy[j][0] else dy
        D[i, j] += s; D[j, i] += s
    M = np.zeros((2 * N, 2 * N))
    M[:N, :N] = K - mu * np.eye(N) - maf * np.diag(stag)
    M[N:, N:] = -(K - mu * np.eye(N)) - maf * np.diag(stag)
    M[:N, N:] = D; M[N:, :N] = D.T
    w, v = np.linalg.eigh(M)
    occ = np.argsort(w)[:N]
    U = v[:N, occ]; V = v[N:, occ]
    return U @ np.linalg.pinv(V, rcond=1e-10)
