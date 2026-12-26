"""Try nested free orbitals at every admissible total spin. Compare variational energies."""
import sys,csv
from pathlib import Path
import numpy as np
from scipy import sparse
from analyze import save
from gap_holdout import designs,src
from models import kinetic,gutz
from controls import krylov,energy
from cases import train,test

def curves(graph,couplings):
    n=graph.n
    K=graph.one_body()
    w,V=np.linalg.eigh(K)
    for idx in np.split(np.arange(len(w)),np.flatnonzero(np.diff(w)>1.e-9)+1):
        if len(idx)>1:
            x=V[:,idx]
            t=np.random.default_rng(954).normal(size=len(w))
            V[:,idx]=x@np.linalg.eigh(x.T@(t[:,None]*x))[1]
    out={u:[] for u in couplings}
    for spin in range(n+1):
        a,b=n+spin,n-spin
        up,p,tu=kinetic(K,a)
        dn,q,td=kinetic(K,b)
        phi=np.outer(np.linalg.det(V[:,:a][up]),np.linalg.det(V[:,:b][dn])).ravel()
        assert abs(phi@phi-1)<1.e-10
        d=np.bitwise_count(p[:,None]&q[None,:]).ravel().astype(float)
        T=sparse.kronsum(td,tu,format='csr')
        # Sector with S_z=spin. Down orbitals lie in the span of the up orbitals.
        # S+ kills the determinant and commutes with H and exp(-gD).
        for U in couplings:
            H=T+sparse.diags(U*d,format='csr')
            trial,g=gutz(H,d,phi) if b else (phi,0.)
            Q=krylov(H,trial,2)
            out[U].append((spin,energy(H,Q[:,:1]),energy(H,Q),g,len(d)))
    return out

def run(graphs,ref,couplings,label):
    rows=[];trials=[]
    for g in graphs:
        a=curves(g,couplings)
        for U,v in a.items():
            n=g.x*g.y
            r=ref[g.label(),U]
            s=min(v,key=lambda t:t[2])
            t=min(v,key=lambda t:t[1])
            assert abs(v[0][2]-float(r['K2']))<2.e-7,(g,U,v[0],r['K2'])
            assert s[2]>=float(r['exact'])-1.e-7
            def err(e):return (e-float(r['exact']))/n
            rows.append(dict(group=label,graph=g.label(),U=U,free_gap=r.get('gap_free',r.get('free_gap')),
               original=err(v[0][2]),best=err(s[2]),selected_spin=s[0],gain=(v[0][2]-s[2])/n,
               spin_by_parent=t[0],by_parent_error=err(t[2]),dimension_multiplier=sum(z[4] for z in v)/v[0][4]))
            for S,parent,e,gutz_g,dim in v:
                trials.append(dict(group=label,graph=g.label(),U=U,S=S,parent=parent,K2=e,g=gutz_g,dim=dim))
        print(label,g.label(),flush=True)
    return rows,trials

def read(path):
    with open(path,newline='') as f:
        return {(r['graph'],int(r['U'])):r for r in csv.DictReader(f)}
def main():
    items=run(designs(),read('new_solutions.csv'),[3,7,13],'new')
    save('spin_scan.csv',items[0]);save('spin_trials.csv',items[1])
    if '--old' in sys.argv:
        sol=read(src/'data'/'predictions.csv')
        for gs,label in [(train,'old_train'),(test,'old_test')]:
            r,t=run(gs,sol,[4,8,12],label)
            items[0].extend(r);items[1].extend(t)
        save('spin_scan.csv',items[0]);save('spin_trials.csv',items[1])
if __name__=='__main__':main()
