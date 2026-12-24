"""Own-code exact frozen-transfer penalty for J1-J2, 4x4 periodic, Sz=0.
Frozen state = exact ground state at J2=0.45; penalty vs exact GS at other J2.
Also 6x4 (24 sites, C(24,12)=2.7M too big dense) skipped; 4x4 dim 12870."""
import itertools, json
import numpy as np

def bonds(Lx,Ly):
    nn=[];diag=[]
    idx=lambda x,y:(x%Lx)*Ly+(y%Ly)
    for x in range(Lx):
        for y in range(Ly):
            nn.append((idx(x,y),idx(x+1,y))); nn.append((idx(x,y),idx(x,y+1)))
            diag.append((idx(x,y),idx(x+1,y+1))); diag.append((idx(x,y),idx(x+1,y-1)))
    return nn,diag

def build(Lx,Ly):
    N=Lx*Ly; basis=[sum(1<<i for i in c) for c in itertools.combinations(range(N),N//2)]
    pos={s:k for k,s in enumerate(basis)}; nn,diag=bonds(Lx,Ly)
    def mat(bl):
        H=np.zeros((len(basis),len(basis)))
        for k,s in enumerate(basis):
            for i,j in bl:
                bi=(s>>i)&1; bj=(s>>j)&1
                H[k,k]+= 0.25 if bi==bj else -0.25
                if bi!=bj:
                    H[pos[s^(1<<i)^(1<<j)],k]+=0.5
        return H
    return N,mat(nn),mat(diag)

out={}
for Lx,Ly in [(4,4)]:
    N,H1,H2=build(Lx,Ly)
    evals,evecs=np.linalg.eigh(H1+0.45*H2)
    psi=evecs[:,0]; e45=evals[0]/N; d45=float(psi@H2@psi)/N
    rows=[]
    for J2 in [0.35,0.40,0.42,0.44,0.45,0.46,0.48,0.50,0.55,0.60]:
        e0=np.linalg.eigvalsh(H1+J2*H2)[0]/N
        ef=float(psi@(H1+J2*H2)@psi)/N
        rows.append(dict(J2=J2,E0=e0,Efrozen=ef,penalty=ef-e0))
    # quadratic fit penalty ~ a*dJ2^2 (dJ2<=0.1)
    d=np.array([r['J2']-0.45 for r in rows if abs(r['J2']-0.45)<=0.1])
    p=np.array([r['penalty'] for r in rows if abs(r['J2']-0.45)<=0.1])
    a=float(np.sum(p*d*d)/np.sum(d**4))
    out[f'{Lx}x{Ly}']=dict(N=N,E45=e45,dEdJ2=d45,quad_a=a,rows=rows)
    print(Lx,Ly,'E45/site',e45,'dE/dJ2/site',d45,'penalty~a dJ2^2 a=',a)
    for r in rows: print(r)
json.dump(out,open('o40_results.json','w'),indent=1)
