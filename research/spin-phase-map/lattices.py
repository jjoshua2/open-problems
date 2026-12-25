"""Finite periodic clusters. A lattice is (primitive vectors, site positions, bond rules);
bonds are found by distance so that no bond list is typed by hand."""
import numpy as np, itertools
s3=np.sqrt(3)

def cluster(A, basis, shells, T):
    """A: rows primitive vectors; basis: cartesian sites; T: integer superlattice (rows).
    shells: list of (distance, coupling, filter or None). Returns N, bonds [(i,j,J)], positions."""
    A=np.array(A,float); basis=np.array(basis,float); T=np.array(T,int); d=A.shape[0]
    nc=abs(round(np.linalg.det(T))); Ti=np.linalg.inv(T)
    cells={}
    R=range(-2*abs(T).sum(),2*abs(T).sum()+1) if d<3 else range(-abs(T).sum(),abs(T).sum()+1)
    def key(c):
        f=np.array(c)@Ti; f=f-np.floor(f+1e-9); return tuple(np.round((f@T)).astype(int))
    for c in itertools.product(R,repeat=d):
        k=key(c)
        if k not in cells: cells[k]=len(cells)
        if len(cells)==nc and False: break
    assert len(cells)==nc,(len(cells),nc)
    nb=len(basis); N=nc*nb; bonds=[]; pos=np.zeros((N,d))
    for k,ci in cells.items(): pos[ci*nb:(ci+1)*nb]=np.array(k)@A+basis
    for (dist,J,flt) in shells:
        if J==0: continue
        for a in range(nb):
            for off in itertools.product(range(-3,4),repeat=d):
                for b in range(nb):
                    r=np.array(off)@A+basis[b]-basis[a]
                    if abs(np.linalg.norm(r)-dist)>1e-6: continue
                    if flt is not None and not flt(a,b,off,r): continue
                    if (tuple(off),b)<=(tuple(-np.array(off)),a) and not ((tuple(off)==(0,)*d) and a<b): continue
                    for k,ci in cells.items():
                        cj=cells[key(np.array(k)+np.array(off))]
                        i,j=ci*nb+a,cj*nb+b
                        if i!=j: bonds.append((i,j,J))
    return N,bonds,pos

def chain(L,J2=0.,delta=0.):
    b=[(i,(i+1)%L,1+delta*(-1)**i) for i in range(L)]
    if J2: b+=[(i,(i+2)%L,J2) for i in range(L)]
    return L,b,np.arange(L)[:,None].astype(float)
def ladder(L,Jr=1.):
    b=[(2*i+s,2*((i+1)%L)+s,1.) for i in range(L) for s in (0,1)]+[(2*i,2*i+1,Jr) for i in range(L)]
    return 2*L,b,np.array([(i,s) for i in range(L) for s in (0,1)],float)
def square(T,J2=0.): return cluster(np.eye(2),[(0,0)],[(1,1,None),(np.sqrt(2),J2,None)],T)
tri=[(1,0),(.5,s3/2)]
def triangular(T,J2=0.): return cluster(tri,[(0,0)],[(1,1,None),(s3,J2,None)],T)
def honeycomb(T,J2=0.): return cluster(np.array(tri)*s3,[(0,0),(0,1.)],[(1,1,None),(s3,J2,None)],T)
def kagome(T,J2=0.): return cluster(np.array(tri)*2,[(0,0),(1,0),(.5,s3/2)],[(1,1,None),(s3,J2,None)],T)
def star(T,Je=1.):   # triangles joined by dimers; Je on the joining bonds
    A=np.array(tri)*(2+s3); c=np.array([(0,0),(1,0),(.5,s3/2)]); cen=c.mean(0); up=c-cen
    # each up-triangle corner meets a down-triangle corner at distance 1 along the outward direction
    r=1/s3; D=np.array([0,2*r+1]) ; dn=-up+D
    return cluster(A,np.vstack([up,dn]),[(1,1.,lambda a,b,o,x:(a<3)==(b<3)),(1,Je,lambda a,b,o,x:(a<3)!=(b<3))],T)
def shuriken(T,Js=1.):  # square-kagome: squares (0-3) plus triangle tips (4,5)
    h=.5; ht=s3/2; a=1+2*ht
    B=[(-h,-h),(h,-h),(h,h),(-h,h),(a/2,0),(0,a/2)]
    return cluster(np.eye(2)*a,B,[(1,1.,lambda p,q,o,x:(p<4)!=(q<4)),(1,Js,lambda p,q,o,x:p<4 and q<4 and o==(0,0))],T)
def cavo(T,Jp=1.,Jd=1.): # CaVO: plaquettes joined by dimers (1/5-depleted square)
    B=[(1,0),(2,1),(1,2),(0,1)]  # square lattice cell vectors (2,1),(-1,2); empty site at (1,1)
    return None
def checkerboard(T,Jx=1.): # corner-sharing tetrahedra in 2D
    A=[(1,1),(1,-1)]; B=[(0,0),(1,0)]
    def f(a,b,o,x):  # crossed plaquettes alternate: sublattice 0 has one diagonal direction, 1 the other
        return a==b and ((a==0)==(abs(x[0]-x[1])<1e-6))
    return cluster(A,B,[(1,1.,None),(np.sqrt(2),Jx,f)],T)
def shastry(T,Jp):  # Shastry-Sutherland: dimer coupling 1, square coupling Jp
    A=np.eye(2)*2; B=[(0,0),(1,0),(1,1),(0,1)]
    def f(a,b,o,x):
        s=tuple(sorted((a,b)))
        return (s==(0,2) and x[0]*x[1]>0 and o==(0,0)) or (s==(1,3) and x[0]*x[1]<0 and o!=(0,0) and
                ((a==1 and o==(1,-1)) or (b==1 and o==(-1,1))))
    return cluster(A,B,[(1,Jp,None),(np.sqrt(2),1.,f)],T)
def mapleleaf(T,Jd=1.):
    # 1/7-depleted triangular lattice, 6 sites per cell; all J=1 except Jd on dimer bonds (not used)
    a=np.array(tri); v1=2*a[0]+a[1]; v2=-a[0]+3*a[1]
    B=[k for k in (i*a[0]+j*a[1] for i,j in [(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)])]
    return cluster([v1,v2],B,[(1,1.,None)],T)
def pyrochlore(T):
    A=np.array([(0,1,1),(1,0,1),(1,1,0)])*np.sqrt(2); B=np.array([(0,0,0),(0,1,1),(1,0,1),(1,1,0)])/np.sqrt(2)
    return cluster(A,B,[(1,1.,None)],T)

def honeycomb_j2j3(T,j): return cluster(np.array(tri)*s3,[(0,0),(0,1.)],[(1,1,None),(s3,j,None),(2,j,None)],T)
def aniso(T,Jp): return cluster(np.eye(2),[(0,0)],[(1,1,None),(np.sqrt(2),Jp,lambda a,b,o,x:x[0]*x[1]>0)],T)
def square_j3(T,J3): return cluster(np.eye(2),[(0,0)],[(1,1,None),(2,J3,None)],T)
