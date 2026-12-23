"""Three-site + pair amplitude features on top of cbf host. F(x)=sum_k lam_k sum_i B_k(i) V_f(i) V_g(i).
Contents: q=n-1, s=nup-ndn, ss=stag*s, p=q^2. conf bit0=up, bit1=down, site=x*ly+y."""
import numpy as np

def spec(lx, ly):
    L = lx * ly; x, y = np.divmod(np.arange(L), ly)
    stag = (-1.0) ** (x + y)
    def orbit(dx, dy):
        return sorted({(sx * dx, sy * dy) for sx in (1, -1) for sy in (1, -1)})
    kernels = {}   # name -> list (dx,dy,wt)
    kernels['ax'] = [(1,0,1.),(-1,0,-1.)]; kernels['ay'] = [(0,1,1.),(0,-1,-1.)]
    kernels['a0'] = [(dx,dy,1.) for dx,dy in orbit(1,0)+orbit(0,1)]
    kernels['aQ'] = [(1,0,1.),(-1,0,1.),(0,1,-1.),(0,-1,-1.)]
    kernels['bx'] = [(dx,dy,float(dx)) for dx,dy in orbit(1,1)]
    kernels['by'] = [(dx,dy,float(dy)) for dx,dy in orbit(1,1)]
    kernels['b0'] = [(dx,dy,1.) for dx,dy in orbit(1,1)]
    kernels['cx'] = [(2,0,2.),(-2,0,-2.)]; kernels['cy'] = [(0,2,2.),(0,-2,-2.)]
    kernels['c0'] = [(dx,dy,1.) for dx,dy in orbit(2,0)+orbit(0,2)]
    G = [(dx,dy) for dx in range(-3,4) for dy in range(-4,5) if 1 < dx*dx+dy*dy <= 16]
    kernels['Gx'] = [(dx,dy,dx*np.exp(-(dx*dx+dy*dy)/8.)) for dx,dy in G if dx]
    kernels['Gy'] = [(dx,dy,dy*np.exp(-(dx*dx+dy*dy)/8.)) for dx,dy in G if dy]
    kernels['G0'] = [(dx,dy,np.exp(-(dx*dx+dy*dy)/8.)) for dx,dy in G]
    shells = [(0,1),(1,0),(1,1),(0,2),(2,0),(1,2),(2,1),(2,2),(0,3),(3,0),(0,4)]
    for si,(dx,dy) in enumerate(shells):
        kernels[f's{si}'] = [(a,b,1.) for a,b in orbit(dx,dy)]
    fields = []  # (content, kernel) content 0=q 1=s 2=ss 3=p 4=const
    fid = {}
    def field(content, kern):
        k = (content, kern)
        if k not in fid: fid[k] = len(fields); fields.append(k)
        return fid[k]
    const = field(4, 'a0')
    terms = []; names = []  # (B, f, g) B 0=const 1=q 2=p 3=s
    FAM = [('q','q','q'),('q','s','s'),('q','p','p'),('q','q','p'),
           ('p','q','q'),('p','s','s'),('p','p','p'),('p','q','p'),
           ('s','s','q'),('s','s','p')]
    cmap = {'q':0,'s':1,'p':3}; bmap = {'q':1,'p':2,'s':3}
    for ch in ('ax','ay','a0','aQ'):
        for B,A,Ap in FAM:
            terms.append((bmap[B], field(cmap[A],ch), field(cmap[Ap],ch))); names.append(f'NN{ch}:{B}:{A}{Ap}')
    def econtent(A):  # ext: spin is staggered
        return {'q':0,'s':2,'p':3}[A]
    for r1,r2 in [('a','b'),('b','b'),('a','c'),('c','c'),('a','G'),('G','G')]:
        for kind in ('x','y','0'):
            for B in ('q','p'):
                for A,Ap in [('q','q'),('s','s'),('p','p'),('q','p')] + ([('p','q')] if r1!=r2 else []):
                    terms.append((bmap[B], field(econtent(A),r1+kind), field(econtent(Ap),r2+kind)))
                    names.append(f'{"E" if kind!="0" else "M"}{r1}{r2}{kind}:{B}:{A}{Ap}')
    for si in range(len(shells)):
        for B,A in [('q','q'),('s','s'),('p','p'),('q','p'),('p','q')]:
            terms.append((bmap[B], field(cmap[A],f's{si}'), const)); names.append(f'pair{si}:{B}:{A}')
    nf = len(fields)
    # W[f,i,j] weight of site j in field f at centre i; src[f]
    W = np.zeros((nf, L, L), np.float32); src = np.zeros(nf, np.int32)
    for fi,(content,kern) in enumerate(fields):
        src[fi] = content
        if content == 4:
            W[fi, np.arange(L), np.arange(L)] = 1.0; continue
        for dx,dy,wt in kernels[kern]:
            j = ((x+dx) % lx)*ly + (y+dy) % ly
            W[fi, np.arange(L), j] += wt
    # touched centres per site: centres i with any W[f,i,j]!=0, plus j itself (B change)
    touch = []
    nz = (np.abs(W) > 0).any(0)  # [i,j]
    for j in range(L):
        t = list(np.nonzero(nz[:,j])[0]); 
        if j not in t: t.append(j)
        touch.append(t)
    T = max(len(t) for t in touch)
    toucha = np.zeros((L,T), np.int32); touchn = np.zeros(L, np.int32)
    for j,t in enumerate(touch): toucha[j,:len(t)] = t; touchn[j] = len(t)
    term = np.array(terms, np.int32)
    return dict(lx=lx, ly=ly, L=L, stag=stag, fields=fields, names=names, W=W, src=src,
                term=term, touch=toucha, touchn=touchn, nf=nf, nt=len(terms))

def contents(conf, sp):
    up = (conf & 1).astype(float); dn = ((conf >> 1) & 1).astype(float)
    q = up+dn-1; s = up-dn; p = q*q
    return [q, s, s*sp['stag'], p, np.ones_like(q)]

def features(conf, sp):
    """conf (n,L) int -> O (n,nt) float64"""
    A = contents(conf, sp); n = len(conf); L = sp['L']
    V = np.empty((n, L, sp['nf']))
    for fi in range(sp['nf']):
        V[:,:,fi] = A[sp['src'][fi]] @ sp['W'][fi].T.astype(float)
    Bv = [np.ones_like(A[0]), A[0], A[3], A[1]]
    O = np.empty((n, sp['nt']))
    for k,(b,f,g) in enumerate(sp['term']):
        O[:,k] = (Bv[b]*V[:,:,f]*V[:,:,g]).sum(1)
    return O
