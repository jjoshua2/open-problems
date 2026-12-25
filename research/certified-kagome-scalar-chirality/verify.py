
import json,sys,hashlib,math,itertools
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from flint import fmpz_mat
D=json.load(sys.stdin) if len(sys.argv)==1 else json.loads(Path(sys.argv[1]).read_text())
src=D['source'];raw=src['raw'].encode()
assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==src['sha']==src['live']
j=json.loads(raw)
assert j['instance_id']=='Heisenberg/kagome_inf' and j['model']=='Heisenberg' and j['lattice']=='kagome' and j['boundary']=='TDL' and j['n_sites']=='inf' and j['params']=={}
# The physical CCW order of A incident honeycomb edge directions, in
# orientation-preserving x,y scaling. B directions are their negatives.
for sign in (1,-1):
    pts=[(sign*x,sign*y) for x,y in ((0,2),(-1,-1),(1,-1))]
    dx,dy=pts[1][0]-pts[0][0],pts[1][1]-pts[0][1]
    ex,ey=pts[2][0]-pts[0][0],pts[2][1]-pts[0][1]
    assert dx*ey-dy*ex>0
U=F(D['U'])
def swap(x,a,b):
    return x^((1<<a)|(1<<b)) if ((x>>a)&1)!=((x>>b)&1) else x
def matrices(n,tris,signs,mz=True):
    states=[x for x in range(1<<n) if not mz or x.bit_count()==n//2];idx={x:i for i,x in enumerate(states)};d=len(states)
    H=np.zeros((d,d),dtype=np.int64);A=np.zeros_like(H)
    for t,sg in zip(tris,signs):
        a,b,c=t
        for i,x in enumerate(states):
            H[i,i]-=3
            for j,k in itertools.combinations(t,2):H[idx[swap(x,j,k)],i]+=2
            y=swap(swap(x,b,c),a,b);z=swap(swap(x,a,b),b,c)
            A[idx[y],i]+=sg;A[idx[z],i]-=sg
    assert np.array_equal(H,H.T) and np.array_equal(A,-A.T)
    return H,A
# Explicit independent physical Pauli sign and normalization on entire three-spin Hilbert.
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.array([[1,0],[0,-1]],complex);P=[X,Y,Z]
Dmat=np.zeros((8,8),complex)
for q in itertools.permutations(range(3)):
    sg=(-1)**sum(q[i]>q[j] for i in range(3) for j in range(i+1,3))
    # bit0 least significant -> rightmost Kronecker order
    Dmat+=sg*np.kron(np.kron(P[q[2]],P[q[1]]),P[q[0]])
h,a=matrices(3,[(0,1,2)],[1],False)
assert np.array_equal(Dmat,2j*a)
assert np.array_equal(-2*a@a,3*np.eye(8,dtype=np.int64)-h)
# |4chi|<=sqrt3 follows exact eigen projector identity and J^2 eigenspectrum.
# Full SU2 scalar (chirality dot cross, and spin exchange); odd n minimal Mz covers all irreps.
def psd(A):
    n=len(A);M=[[F(int(A[i,j])) for j in range(n)] for i in range(n)]
    for k in range(n):
        p=M[k][k]
        assert p>=0
        if p==0:
            assert all(M[i][k]==0 for i in range(k+1,n))
            continue
        for i in range(k+1,n):
            for j in range(i,n):
                M[i][j]-=M[i][k]*M[j][k]/p;M[j][i]=M[i][j]
    return True
# Exact bow-tie identity 8I−(J1±J2)^2 PSD.
bow=[]
for sign in (1,-1):
    H,A=matrices(5,[(0,1,2),(0,3,4)],[1,sign],False)
    M=8*np.eye(len(A),dtype=np.int64)+A@A
    assert psd(M)
    bow.append(dict(sign=sign,full_dimension=len(A),PSD=True))
# Geometry census on finite compatible honeycomb tori; kagome spins are edges.
def geometry(L):
    A=[(0,i,j) for i in range(L) for j in range(L)]
    B=[(1,i,j) for i in range(L) for j in range(L)]
    vertices=A+B;adj={v:set() for v in vertices};edges={}
    for v in A:
        _,i,j=v
        for w in [(1,i,j),(1,(i-1)%L,j),(1,i,(j-1)%L)]:
            adj[v].add(w);adj[w].add(v);edges[len(edges)]=(v,w)
    assert all(len(adj[v])==3 for v in vertices)
    incidence={v:set() for v in vertices}
    for idx,(a,b) in edges.items():incidence[a].add(idx);incidence[b].add(idx)
    # triangle edges in line graph uniquely covered by triangle centers
    bonds={tuple(sorted((a,b))) for v in vertices for a,b in itertools.combinations(incidence[v],2)}
    assert len(bonds)==3*len(vertices)==2*len(edges)
    cnt={v:0 for v in vertices};paths=0
    def walk(p):
        nonlocal paths
        if len(p)==5:
            assert len(set(p))==5
            assert all((p[i+1] in adj[p[i]]) and all(p[j] not in adj[p[i]] for j in range(i+2,5)) for i in range(4))
            assert len(set.union(*(incidence[v] for v in p)))==11
            paths+=1
            for v in p:cnt[v]+=1
        else:
            for w in adj[p[-1]]:
                if w not in p:walk(p+[w])
    for v in vertices:walk([v])
    assert paths==24*len(vertices) and set(cnt.values())=={120}
    return dict(L=L,triangle_count=len(vertices),spins=len(edges),bonds=len(bonds),ordered_paths=paths,coverage=120)
geo=[geometry(L) for L in (6,8,10)]
# Main exact Hermitian positivity certificate. Floating Cholesky is only a proposer,
# exact integer matrix arithmetic and strict row diagonal dominance certify each.
tris=[(0,1,2),(0,3,4),(3,5,6),(5,7,8),(7,9,10)]
scale=2**24
def fl(A):
    return fmpz_mat(A.shape[0],A.shape[1],[int(x) for x in A.ravel()])
def exact_pos(sgn):
    H,A=matrices(11,tris,sgn,True)
    n=len(H);Br=250*H+9412*np.eye(n,dtype=np.int64);Bi=-1000*A
    # 1000*(Hphys-J+9.412 I), reserve half a unit.
    X=Br.astype(float)+1j*Bi.astype(float)-.5*np.eye(n)
    L=np.linalg.cholesky(X)
    assert np.max(np.abs(L))*scale<2**53
    Kr=np.rint(L.real*scale).astype(np.int64);Ki=np.rint(L.imag*scale).astype(np.int64)
    R,I=fl(Kr),fl(Ki)
    E=fl(Br)*(scale*scale)-R*R.transpose()-I*I.transpose()
    Fm=fl(Bi)*(scale*scale)-I*R.transpose()+R*I.transpose()
    margin=None
    for i in range(n):
        assert int(Fm[i,i])==0
        row=int(E[i,i])-sum(abs(int(E[i,j]))+abs(int(Fm[i,j])) for j in range(n) if j!=i)
        assert row>0
        margin=row if margin is None else min(row,margin)
    # Integer residual strict on all rows; diagonal dominance of Hermitian form
    # via |complex offdiag| <= |Re|+|Im|, hence B+iC positive.
    return dict(signs=sgn,dimension=n,exact_min_row_residual=margin,scale=scale,strict=True)
rows=[exact_pos([1,1,s2,s3,1]) for s2,s3 in itertools.product((1,-1),repeat=2)]
B=F(3,2)*U+F(9412,5000)
assert 0<B and B*B<3
C=B/4
thermal=[]
for theta in (F(0),F(1,20),F(1,10),F(1,5),F(1,4)):
    e=U+F(7,10)*theta
    local=max(F(0),(F(3,2)-3*e)/16)
    adj=min(F(3,16),(F(5,2)+3*e)/16)
    thermal.append(dict(kBT_over_J=theta,chi_squared_local_lower=local,adjacent_abs_symcorr_average_upper=adj))
print(json.dumps(dict(source=src['sha'],U=U,geometry=geo,bowtie=bow,PSD=rows,mean_chirality_abs_upper=C,TDL_chirality_second_moment_upper=C*C,trivial_second_moment=F(3,16),relative_squared_cap_ratio=C*C/F(3,16),local_thermal=thermal),default=str,indent=2))
