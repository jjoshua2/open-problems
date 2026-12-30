import numpy as np, math
def run(sites,L):
    N=len(sites);V=np.prod(L);a=5/min(L)
    # hessian of ewald pair potential
    from math import erfc
    ns=np.array([(i,j,k) for i in range(-3,4) for j in range(-3,4) for k in range(-3,4)])*L
    g=np.array([(i,j,k) for i in range(-12,13) for j in range(-12,13) for k in range(-12,13) if (i,j,k)!=(0,0,0)])*(2*np.pi/L)
    g2=(g**2).sum(1);m=g2<4*a*a*30;g=g[m];g2=g2[m];w=4*np.pi/V*np.exp(-g2/4/a/a)/g2
    def H(d):
        h=-(g*(w*np.cos(g@d))[:,None]).T@g
        R=d+ns;r=np.sqrt((R**2).sum(1));k=r*a<8;R=R[k];r=r[k]
        e=np.array([erfc(a*x) for x in r]);x=2*a/np.sqrt(np.pi)*np.exp(-(a*r)**2)
        f1=-e/r**2-x/r                       # v'
        f2=2*e/r**3+2*x/r**2+2*a*a*x         # v''
        h+=(R*((f2-f1/r)/r**2)[:,None]).T@R+np.eye(3)*(f1/r).sum()
        return h
    D=np.zeros((3*N,3*N))
    c={}
    for i in range(N):
        for j in range(N):
            if i==j: continue
            d=sites[i]-sites[j];d-=L*np.round(d/L);key=tuple(np.round(d,6))
            if key not in c:c[key]=H(d)
            D[3*i:3*i+3,3*j:3*j+3]=-c[key];D[3*i:3*i+3,3*i:3*i+3]+=c[key]
    ev=np.linalg.eigvalsh((D+D.T)/2)
    return ev.min(),np.sqrt(np.clip(ev,0,None)).sum()/2/N
def box(n):
    n=np.array(n);A=(8*np.pi/3)**(1/3)  # bcc cubic a, rs=1
    s=np.array([(i+o,j+o,k+o) for i in range(n[0]) for j in range(n[1]) for k in range(n[2]) for o in(0,.5)])*A
    return s,n*A
for n in [(3,3,2),(3,3,3)]:
    s,L=box(n);mn,z=run(s,L)
    print(len(s),mn,z,{r:round(1e6*(-0.895929/r+z/r**1.5),1) for r in(50,80,86.6,87.1,100)})
# 64 and 216: primitive bcc supercell, use full lattice sums by supercell q-points is equivalent to larger cube; Fourier from (n,n,n) cubes
def prim(m):
    # q-grid of m^3 primitive cell from a cube with 2m^3 cubic cells is too large; do Bloch sum directly
    A=(8*np.pi/3)**(1/3);a1=A/2*np.array([[-1,1,1],[1,-1,1],[1,1,-1]]);B=2*np.pi*np.linalg.inv(a1).T;v=A**3/2
    al=2.0/A
    Rn=np.array([(i,j,k) for i in range(-7,8) for j in range(-7,8) for k in range(-7,8)if (i,j,k)!=(0,0,0)])@a1
    G=np.array([(i,j,k) for i in range(-8,9) for j in range(-8,9) for k in range(-8,9)])@B
    r=np.sqrt((Rn**2).sum(1));k=al*r<7;Rn=Rn[k];r=r[k]
    e=np.array([math.erfc(al*x) for x in r]);x=2*al/np.sqrt(np.pi)*np.exp(-(al*r)**2)
    f1=-e/r**2-x/r;f2=2*e/r**3+2*x/r**2+2*al*al*x
    hr=((f2-f1/r)/r**2)[:,None,None]*Rn[:,:,None]*Rn[:,None,:]+(f1/r)[:,None,None]*np.eye(3)
    def rec(q):
        K=G+q;k2=(K**2).sum(1);ok=k2>1e-9;K=K[ok];k2=k2[ok]
        return (K*(4*np.pi/v*np.exp(-k2/4/al/al)/k2)[:,None]).T@K
    r0=rec(np.zeros(3));t=0
    for i in range(m):
        for j in range(m):
            for l in range(m):
                q=np.array([i,j,l])/m@B
                if i==j==l==0: continue
                D=(hr*(1-np.cos(Rn@q))[:,None,None]).sum(0)+rec(q)-r0
                t+=np.sqrt(np.clip(np.linalg.eigvalsh(D),0,None)).sum()/2
    return t/m**3
for m in(4,6,10):
    z=prim(m);print(m**3,z,{r:round(1e6*(-0.895929/r+z/r**1.5),1) for r in(80,90,100,125)})
