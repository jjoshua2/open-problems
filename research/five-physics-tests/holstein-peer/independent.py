"""Independent integer contraction of the supplied six-state Holstein trial."""
from hashlib import sha256
from itertools import product
from json import loads
from math import factorial
from pathlib import Path

payload = (Path(__file__).resolve().parents[1] / 'holstein' / 'trial6.json').read_bytes()
digest = sha256(payload).hexdigest()
assert digest == 'bce0506979d59175f5d57f9ddbe627d5edb8d9a66d9fa651ba2307f53cfcf102'
print('trial sha256', digest)
data = loads(payload)
A, q = data['a'], data['q']
assert q == [-1, 0, 0, 1, 1, 2] and len(A) == 2 and q[1] == 0
D, R, S, J = 6, range(6), range(2), range(8)
pairs = list(product(R, repeat=2))
for s, block in enumerate(A):
    assert len(block) == len(J)
    for M in block:
        assert len(M) == D and all(len(row) == D for row in M)
        for u,v in pairs:
            assert type(M[u][v]) is int and (not M[u][v] or q[u]+q[v] == s)

# Scale (a + g (s - 1/2)) by 4 and apply to each physical ket.
def displaced(s, j, u, v):
    lowered = (j+1)*A[s][j+1][u][v] if j+1 in J else 0
    return 4*lowered + (6*s-3)*A[s][j][u][v]

def transfer(kernel):
    # Each outer index is the right pair. Sparse entries store the left pair.
    return [ [(k, x) for k, (u,w) in enumerate(pairs)
              if (x := kernel(u,v,w,z))] for v,z in pairs ]

def apply(matrix, vector):
    return [sum(c*vector[k] for k,c in row) for row in matrix]

I = transfer(lambda u,v,w,z: sum(factorial(j)*A[s][j][u][v]*A[s][j][w][z]
                                 for j in J for s in S))
B = transfer(lambda u,v,w,z: sum(factorial(j)*displaced(s,j,u,v)*displaced(s,j,w,z)
                                 for j in J for s in S))
F = transfer(lambda u,v,w,z: sum(factorial(j)*A[0][j][u][v]*A[1][j][w][z]
                                 for j in J))

# Cross-check the smallest block by enumerating the two physical labels.
def two_sites():
    norm = total16 = 0
    def amp(s,j,k):
        return sum(A[s][j][1][u] * A[s][k][u][1] for u in R)
    for s,j,k in product(S,J,J):
        x = amp(s,j,k)
        weight = factorial(j)*factorial(k)
        norm += weight*x*x
        # H_onsite summed = N_1+N_2 - 9/8 + (6s-3)/4 sum(a+a^dagger)
        hx = (16*(j+k)-18)*x - 16*amp(1-s,j,k)
        for jj,kk,f in [(j-1,k,1),(j+1,k,j+1),(j,k-1,1),(j,k+1,k+1)]:
            if jj in J and kk in J:
                hx += 4*(6*s-3)*f*amp(s,jj,kk)
        total16 += weight*x*hx
    return norm, total16

end = pairs.index((1,1))
norm = [int(k == end) for k in range(D*D)]
total = partial = [0]*(D*D)
scale = 10**12
for L in range(1, 1025):
    # Energy vector includes every onsite term and all completed bonds.
    next_norm = apply(I,norm)
    total = [old + b - 18*n - 32*f for old,b,n,f in
             zip(apply(I,total),apply(B,norm),next_norm,apply(F,partial))]
    partial = apply(F,norm)
    norm = next_norm
    if L == 2:
        assert two_sites() == (norm[end], total[end])
    if L in (2, 32, 128, 1024):
        num, den = total[end], 16*L*norm[end]
        assert den > 0
        upper = -((-num*scale)//den)
        cost = -1336327045060 - upper
        print('L', L, 'norm bits', norm[end].bit_length(), 'energy <=', upper,
              'D >=', cost, 'D - D(2) >=', cost-61008897275, '(all times 1e-12)')
        if L in (32,128,1024):
            assert upper < -1397336000000 and cost > 61008897275
            assert upper == {32:-1401618444131,128:-1408932283039,1024:-1411065486087}[L]

# Long-block extension for the global peak bracket. Keep componentwise integer
# lower/upper bounds after multiplying the true vector by 2^128 / a^L.
# The choice of the positive integer a influences precision only.
a = 36769759670685500
def apply_interval(matrix, vector):
    lo, hi = vector
    return ([sum(c*(lo[k] if c>=0 else hi[k]) for k,c in row) for row in matrix],
            [sum(c*(hi[k] if c>=0 else lo[k]) for k,c in row) for row in matrix])

def reduce_interval(lo,hi):
    return [x//a for x in lo], [-((-x)//a) for x in hi]

def advance(norm, total, partial):
    low, high = apply_interval(I,norm)
    bl, bh = apply_interval(B,norm)
    fl, fh = apply_interval(F,partial)
    tl, th = apply_interval(I,total)
    return (reduce_interval(low, high),
            reduce_interval([x+b-18*n-32*f for x,b,n,f in zip(tl,bl,high,fh)],
                            [x+b-18*n-32*f for x,b,n,f in zip(th,bh,low,fl)]),
            reduce_interval(*apply_interval(F,norm)))

initial = [int(k==end)<<128 for k in range(D*D)]
zero = [0]*(D*D)
nz, te, pf = (initial,initial), (zero,zero), (zero,zero)
for L in range(1,32769):
    nz, te, pf = advance(nz,te,pf)
    if L in (1024,32768):
        assert nz[0][end] > 0 and te[1][end] < 0
        lower = te[0][end]*scale//(16*L*nz[0][end])
        upper = -((-te[1][end]*scale)//(16*L*nz[1][end]))
        print('L', L, 'energy in', (lower,upper), 'D >=', -1336327045060-upper, '(times 1e-12)')
        if L == 1024:
            assert lower*den <= num*scale <= upper*den
        else:
            assert -1336327045060-upper == 75033661091
            assert -1336327045060-upper-61008897275 == 14024763816
