import numpy as np, itertools
from fluxsolve import geometry, faces
from flux2 import color

def system(ext, fu, fd):
    N, b, c, adj, mv, tetras, L, cents, kinds = geometry('pyrochlore-cubic', ext)
    col = color(tetras)
    bidx = {frozenset(e): n for n, e in enumerate(b)}
    rows=[]; rhs=[]
    for k, t in enumerate(tetras):
        target = fu if col[k]==0 else fd
        for tri in faces(t, c, mv):
            row=np.zeros(len(b))
            for a,d in zip(tri, tri[1:]+tri[:1]):
                e=frozenset((a,d)); i,j=b[bidx[e]]
                row[bidx[e]] += 1 if (a==i and d==j) else -1
            rows.append(row); rhs.append(target)
    return N, b, np.array(rows), np.array(rhs), col

if __name__ == '__main__':
 for ext in [(1,1,1),(2,2,2)]:
  for name,fu,fd in [('uniform',np.pi/2,np.pi/2),('staggered',np.pi/2,-np.pi/2)]:
    N,b,A,y,col = system(ext,fu,fd)
    # consistency: project y orthogonal to row space? check residual of least squares
    phi,_,_,_ = np.linalg.lstsq(A,y,rcond=None)
    r = A@phi - y
    # reduce mod 2pi? phases are real, inconsistency mod 2pi is harder. Check real residual
    print(ext, name, 'max |A phi - y|', np.max(np.abs(r)), 'rms', np.sqrt(np.mean(r**2)), 'rank', np.linalg.matrix_rank(A))
    # nullspace relations: left null vectors
    u,s,vt = np.linalg.svd(A)
    null = u[:, s.size:] if s.size < u.shape[1] else np.zeros((len(y),0))
    # left null: vectors with A^T z = 0
    uu,ss,vtt = np.linalg.svd(A.T)
    ln = uu[:, np.sum(ss>1e-8):]
    print('  left null dim', ln.shape[1], 'max |ln^T y|', np.max(np.abs(ln.T@y)) if ln.shape[1] else None)
