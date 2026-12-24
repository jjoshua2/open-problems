import numpy as np, struct, sys
def read(fn):
    b = open(fn,'rb').read(); M, n, nr = struct.unpack('iii', b[:12]); off = 12
    K = np.frombuffer(b, np.int32, 3*M, off).reshape(M,3); off += 12*M
    st = np.frombuffer(b, np.uint64, n, off); off += 8*n
    V = {}
    for l in range(nr):
        rs = struct.unpack('d', b[off:off+8])[0]; off += 8
        V[rs] = np.frombuffer(b, np.float64, n, off).copy(); off += 8*n
    occ = np.stack([(st >> np.uint64(8*(6-k))) & np.uint64(255) for k in range(7)], 1).astype(int)
    return K, occ, V
if __name__ == '__main__':
    K, occ, V = read(sys.argv[1])
    print(len(K), occ.shape, list(V))
    for rs, v in V.items():
        a = np.abs(v); o = np.argsort(-a)
        print('rs', rs, 'norm', (v*v).sum(), 'top', a[o[0]], 'n>1e-2', (a>1e-2).sum(), 'n>1e-3', (a>1e-3).sum(), 'n>1e-4', (a>1e-4).sum(), 'n>1e-5', (a>1e-5).sum(), 'n>1e-6', (a>1e-6).sum())
        w = np.cumsum(a[o]**2); print('   weight in top 100/1000/10000/1e5:', [w[min(k,len(w)-1)] for k in (100,1000,10000,100000)])
