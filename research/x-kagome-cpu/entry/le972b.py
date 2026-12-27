import ctypes, numpy as np, pair, json
c=pair.dirac(18,18); N=c.N
z=np.load('../bounded/long_L18_lan_t0.2_seed11.npz')
X=z['xs'].reshape(-1,N)[:2].astype(np.int32)
sc=json.load(open('../bounded/scan18_s11.json'))
tw=np.array([0.2, sc['m'], 1e-8, 2.0])
o, rb, err=c.probe(X, tw)
D=ctypes.CDLL('./libfast.so'); D.qmbl_init(('kagome-18x18_972_P/state.bin').encode())
P=lambda a: a.ctypes.data_as(ctypes.c_void_p)
def lp(x):
    x=np.ascontiguousarray(x, np.int8)
    re, im=np.empty(len(x)), np.empty(len(x))
    D.logpsi(P(x), len(x), N, P(re), P(im))
    return re, im
for k,x in enumerate(X):
    F0=o[k,3]
    E=0.0
    neigh=[]
    for b,(i,j) in enumerate(zip(c.bi, c.bj)):
        i,j=int(i),int(j)
        if x[i]==x[j]:
            E += 0.25; continue
        E += 0.5*rb[k,b,0]*rb[k,b,2]/F0 - 0.25
        yy=x.copy(); yy[i]=-yy[i]; yy[j]=-yy[j]
        neigh.append(yy)
    rows=np.vstack([x[None], np.array(neigh)])
    re, im=lp(rows)
    Ep=0.0
    anti=0
    for b,(i,j) in enumerate(zip(c.bi, c.bj)):
        i,j=int(i),int(j)
        if x[i]==x[j]:
            Ep += 0.25; continue
        anti += 1
        ratio=np.exp(re[anti]-re[0])*np.cos(im[anti]-im[0])
        Ep += 0.5*ratio - 0.25
    print(k, 'probe', E/N, 'pack', Ep/N, 'diff', Ep/N-E/N, 'rows', len(rows), flush=True)
