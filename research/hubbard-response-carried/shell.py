"""which 4 of the 8 degenerate mean-field orbitals of 8x48 at 176+176 to fill: Hartree-Fock energy in the open shell, then list classes of minima"""
import numpy as np, hubbf as H, mf, pbf, cells as J, scipy.optimize as so
l=H.Lattice(8,48); L=l.L; A=mf.hmf(l,J.MF0,8,-0.5); hu,hd=A[:L,:L],-A[L:,L:]; hm=np.diag(np.diag(hu-hd)/2); h=np.block([[(hu+hd)/2,hm],[hm,(hu+hd)/2]]); e,v=np.linalg.eigh(h)
T=np.zeros((L,L)); [np.add.at(T,(np.arange(L),l.nn[:,d]),-1.) for d in range(4)]; T2=np.kron(np.eye(2),T)
C=v[:,:348]; D=v[:,348:356]; U=8.
def dens(W): a,b=W[:L],W[L:]; return (a*a).sum(1),(b*b).sum(1),(a*b).sum(1)
c0=dens(C); tk=(D*(T2@D)).sum(0); print("kinetic spread",np.ptp(tk),"C kinetic",(C*(T2@C)).sum())
def E(W4): x=dens(D@W4); u,d,m=[p+q for p,q in zip(c0,x)]; return U*(u*d-m*m).sum()+np.trace((D@W4).T@T2@(D@W4))
live=v[:,372:376]; x=dens(live); u,d,m=[p+q for p,q in zip(c0,x)]; El=U*(u*d-m*m).sum()+(live*(T2@live)).sum()
rng=np.random.default_rng(0); res=[]
def f(z): q,_=np.linalg.qr(z.reshape(8,4)); return E(q)
for t in range(24):
    r=so.minimize(f,rng.normal(size=32),method="BFGS",options=dict(maxiter=200)); q=np.linalg.qr(r.x.reshape(8,4))[0]; res.append((r.fun,q))
res.sort(key=lambda z:z[0]); print("HF of live choice",El/384); 
for F,q in res[::3]:
    u,d,m=dens(D@q); n=(u+d).reshape(-1); s=np.sqrt((u-d)**2/4+m*m); print(round(F/384,6),"density of the four: x-var",np.ptp([n[l.x==i].sum() for i in range(8)]).round(3),"y-var",np.ptp([n[l.y%8==0][:0].sum()] or [0]),"by stripe",np.round([n[l.y//8==k].sum() for k in range(6)],2), "x profile",np.round([n[l.x==i].sum() for i in range(4)],2), "sz",(u-d).sum().round(3),"sx",(2*m).sum().round(3))
print("random fill",np.mean([f(rng.normal(size=32)) for _ in range(20)])/384); np.savez("shell.npz",q=res[0][1],F=[r[0] for r in res],Q=[r[1] for r in res])
