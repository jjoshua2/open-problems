import numpy as np

def orbitals_open(L, n):
    # open chain one-body eigenvectors
    h=np.zeros((L,L))
    for i in range(L-1):
        h[i,i+1]=h[i+1,i]=-1
    e,v=np.linalg.eigh(h)
    return e, v[:, :n]

def orbitals_periodic(L, n, twist=0.0):
    # momenta
    ks=[(2*np.pi*m + twist)/L for m in range(L)]
    # energies -2 cos k, but hopping sign already in -1
    data=[]
    for m,k in enumerate(ks):
        vec=np.array([np.exp(1j*k*x) for x in range(L)])/np.sqrt(L)
        data.append((-2*np.cos(k), vec))
    data.sort(key=lambda z: z[0].real)
    e=np.array([z[0].real for z in data])
    v=np.stack([z[1] for z in data[:n]], axis=1)
    return e, v

def corr(v):
    # G_ij = <c_i^dag c_j>
    return v @ v.conj().T

def expect_ndd_D(G, bc):
    L=G.shape[0]
    n=np.real(np.diag(G))
    # one spin
    bonds=[(i,i+1) for i in range(L-1)] + ([(L-1,0)] if bc=='P' else [])
    # density correlation <n_i n_j> = n_i n_j - |G_ij|^2 for i!=j
    def nn(i,j):
        if i==j:
            return n[i]
        return n[i]*n[j] - abs(G[i,j])**2
    # defect = 1 - a - b + 2ab, spins independent identical
    # <defect_i> = 1 - 2 n_i + 2 n_i^2? <ab>=n_i^2 since independent spins, <a>=<b>=n_i
    D=0.0
    for i in range(L):
        D += n[i]*n[i]
    Ndd=0.0
    for i,j in bonds:
        # E[defect_i defect_j]
        # expand
        # terms
        ai_bi = None
        # Use inclusion via moments of a,b,c,d
        # <a>=n_i, <c>=n_j, <ac>=nn_up(i,j), <bd>=nn_down=same
        # <ab>=n_i^2, <cd>=n_j^2
        # <a d> = <a><d> = n_i n_j
        # <b c> = n_i n_j
        # <a b c> = <a c> n_i? b independent, <ab c> = <ac> * <b> = nn(i,j)*n_i
        # compute systematically
        # defect_i defect_j = (1 - a - b + 2ab)(1 - c - d + 2cd)
        # expectation using independence of spins
        def E(poly):
            pass
        ni,nj=n[i],n[j]
        ac=nn(i,j)
        # list monomials
        # 1
        val = 1
        # -(a) -(b) -(c) -(d)
        val += -ni - ni - nj - nj
        # 2ab + 2cd
        val += 2*ni*ni + 2*nj*nj
        # a c + a d + b c + b d
        val += ac + ni*nj + ni*nj + ac
        # -2 a cd -2 b cd -2 c ab -2 d ab
        # a cd = a * c * d, c and d different spins: <a c> * <d> = ac * nj
        val += -2*(ac*nj) -2*(ac*nj) -2*(ac*ni) -2*(ac*ni)
        # 4 ab cd = 4 <ac><bd> = 4 ac^2
        val += 4*ac*ac
        Ndd += val
    return Ndd, D, Ndd/D

for L in [4,6,8,10,12,16,20,40,80]:
    if L%2: continue
    e,v=orbitals_open(L, L//2)
    G=corr(v)
    Ndd,D,r=expect_ndd_D(G,'O')
    print(f'O{L} U=0 r={r:.6f} Ndd={Ndd:.5f} D={D:.5f} gap={e[L//2]-e[L//2-1]:.4f}')
    # periodic
    e,v=orbitals_periodic(L, L//2)
    # check degeneracy
    G=corr(v)
    Ndd,D,r=expect_ndd_D(G,'P')
    print(f'P{L} U=0 filled-lowest r={r:.6f} Ndd={Ndd:.5f} D={D:.5f} Elevels around {e[L//2-1]:.4f} {e[min(L//2,L-1)]:.4f}')
