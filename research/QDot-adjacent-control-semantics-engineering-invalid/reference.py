"""Independent exact math checks for invented generic fixtures only.
No import of original physics/target modules, no archived data, no real endpoint.
"""
from fractions import Fraction as F
from itertools import permutations

def rank(rows):
    M=[list(map(F,row)) for row in rows]; r=0
    for c in range(len(M[0])):
        nz=next((j for j in range(r,len(M)) if M[j][c]),None)
        if nz is None: continue
        M[r],M[nz]=M[nz],M[r]; v=M[r][c]; M[r]=[x/v for x in M[r]]
        for j in range(len(M)):
            if j!=r:
                q=M[j][c]; M[j]=[a-q*b for a,b in zip(M[j],M[r])]
        r+=1
    return r
def sgn(p):
    return (-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
def M(a,b):
    # action on (u.u, u.v, v.v, u×v) under u'=a0*u+a1*v, v'=b0*u+b1*v
    p,q=a;r,s=b
    return [[p*p,2*p*q,q*q,0],[p*r,p*s+q*r,q*s,0],[r*r,2*r*s,s*s,0],[0,0,0,p*s-q*r]]
def tr(m):return list(zip(*m))
def main():
    xs=[F(0),F(1,2),F(1)]
    bottom=[min(x,1-x) for x in xs]; assert bottom==[0,F(1,2),0]
    lower_chord=(bottom[0]+bottom[2])/2
    assert lower_chord<bottom[1]
    upper=[F(9,25)*x+F(16,25)*(1-x) for x in xs]
    assert all(u>=m for u,m in zip(upper,bottom)) and upper[1]==(upper[0]+upper[2])/2
    higher=[max(x,1-x) for x in xs];assert higher[1]<(higher[0]+higher[2])/2
    print('chord bottom',bottom,'fixed normalized trial',upper,'higher nonconcavity',higher)
    # Orthogonal complement to (1,0,0) has diag 2,5. Wrong removed
    # direction (1,1,0) leaves vector (1,-1,0) with energy -1/2.
    d=[-3,2,5]; check=sum(v*v*w for v,w in zip([1,-1,0],d))/F(2)
    assert check==F(-1,2) and min(d[1:])==2
    print('codim complement',d[1:],'wrong direction',check,'radial n=1 bounds',[m+2 for m in (2,3)])
    # K1 exchange on explicit relative Jacobi coordinates.
    k1_exchange=[[-1,0,0,0],[0,-1,0,0],[0,0,1,0],[0,0,0,1]]
    assert rank([[k1_exchange[i][j]+(i==j) for j in range(4)] for i in range(4)])==2
    # On tx,ty derivative for rotation, real skew (0,-1;1,0), complex eigen ±i.
    for e in (1j,-1j):
        v=[1,-e]; rot=[-v[1],v[0]]; assert rot==[e*a for a in v]
    # For K2 all six particle permutations act on plain u=r2-r1,v=r3-r1.
    pos=[(0,0),(1,0),(0,1)]; constraints=[]
    for p in permutations(range(3)):
        a=tuple(pos[p[1]][j]-pos[p[0]][j] for j in range(2))
        b=tuple(pos[p[2]][j]-pos[p[0]][j] for j in range(2))
        R=M(a,b);sign=sgn(p);assert R[3]==[0,0,0,sign]
        rows=tr(R)
        constraints.extend([[rows[i][j]-sign*(i==j) for j in range(4)] for i in range(4)])
    assert rank(constraints)==3 and all(row[3]==0 for row in constraints)
    print('K1 antisymmetric dimension 2 real; K2 alternating rank',rank(constraints),'unique oriented area (even inversion, odd reflection)')
    # spin permutation sum on three minority-spin positions (each transposition).
    ps=[(1,0,2),(2,1,0),(0,2,1)]
    sm=[[F(3,4)*(i==j)+sum(p[j]==i for p in ps) for j in range(3)] for i in range(3)]
    for v,e in [([1,1,1],F(15,4)),([1,-1,0],F(3,4)),([0,1,-1],F(3,4))]:
        assert [sum(a*b for a,b in zip(row,v)) for row in sm]==[e*b for b in v]
    print('spin eigenvalues 15/4,3/4,3/4')
    N=[[2,1],[1,2]]; H=[[10,1],[1,9]]; Mx=[[1,F(-1,4)],[F(-1,4),F(1,2)]]; B=[[1,1],[1,1]]
    def a(x,power=2):return [[F(H[i][j])+x*Mx[i][j]-(1+x/3)*N[i][j]-x**power/(1+x)*B[i][j] for j in range(2)] for i in range(2)]
    def det(m):return m[0][0]*m[1][1]-m[0][1]*m[1][0]
    lo,mi,hi=[a(x) for x in (F(1),F(3,2),F(2))]
    assert all(m[0][0]>0 and det(m)>0 for m in (lo,hi,mi))
    diff=[[mi[i][j]-(lo[i][j]+hi[i][j])/2 for j in range(2)] for i in range(2)]
    assert diff==[[F(1,60)]*2]*2 and det(diff)==0
    lo1,mi1,hi1=[a(x,1) for x in (F(1),F(3,2),F(2))]
    diff1=[[mi1[i][j]-(lo1[i][j]+hi1[i][j])/2 for j in range(2)] for i in range(2)]
    assert diff1[0][0]<0
    print('coupled endpoint determinants',det(lo),det(hi),'interior',det(mi),'Loewner difference',diff,'missing square mutant',diff1)
    Fm=[[2,3],[3,4]]; P=[[1,0],[0,0]]; G=[[2,0],[0,3]]
    def mm(a,b):return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    f2=mm(Fm,Fm); fpf=mm(mm(Fm,P),Fm)
    ex=mm(mm(G,[[f2[i][j]-fpf[i][j] for j in range(2)]for i in range(2)]),G)
    assert ex==[[36,72],[72,144]] and det(ex)==0 and ex[0][0]>0
    assert mm(mm(G,fpf),G)!=ex
    print('full exterior',ex,'rank-one PSD, not projected component')
    print('INDEPENDENT GENERIC MATH PASS')
if __name__=='__main__':main()
