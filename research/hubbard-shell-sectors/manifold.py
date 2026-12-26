"""Full kinetic shell test. No target eigenvectors enter the calculation."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from pathlib import Path
from itertools import combinations, product
import argparse,csv,time
from cases import train,test
from models import Model,normalized
from controls import krylov
from paths import path_vectors,base,resolved,spectrum

def manifold(model):
    eig,C=np.linalg.eigh(model.K)
    k=model.spec.n
    frozen=np.flatnonzero(eig<eig[k-1]-1.e-8)
    active=np.flatnonzero(abs(eig-eig[k-1])<=1.e-8)
    arr=[]
    for selection in combinations(active,k-len(frozen)):
        orbit=C[:,[*frozen,*selection]]
        arr.append(np.linalg.det(orbit[model.occ]))
    arr=np.stack(arr)
    assert np.linalg.norm(arr@arr.T-np.eye(len(arr)))<1e-9
    return arr

def shell_bench(model,orbitals,u,g):
    H=model.H(u)
    # Since the vectors are all free eigenvectors before the diagonal
    # reweighting, the rightmost zero-hop-change operator can be eliminated.
    # Keep it for the split T,D comparisons rather than inferring them from
    # the resolved spaces. Add separately orthonormalized K vectors.
    names=['I','D','DD','+','-','D+','D-','++','+-','-+','--','0+','0-',
           'T','DT','TD','TT','K1','K2','K3','K4','K5','K6']
    cnt=len(orbitals)**2
    ncol=len(names)
    X=np.empty((len(model.d),ncol*cnt),order='F')
    factor=np.exp(-g*model.d)
    for r,(a,b) in enumerate(product(orbitals,repeat=2)):
        p=normalized(np.outer(a,b).ravel()*factor)
        B=path_vectors(model,p)
        Q=krylov(H,p,6)
        for j,name in enumerate(names):
            col=X[:,r*ncol+j]
            if name[0]=='K':
                step=int(name[1])
                col[:]=Q[:,step] if step<Q.shape[1] else 0.
            else: col[:]=B[name]
    G=X.T@X
    A=np.empty_like(G)
    for j in range(0,len(A),32):
        A[:,j:j+32]=X.T@(H@X[:,j:j+32])
    del X
    # Bypass tiny, structurally zero columns. Check Ritz quotients.
    out={'ndets':cnt}
    sets={'s0':['I'], 'sK2':['I','K1','K2'], 'sK4':['I','K1','K2','K3','K4'],
          'sK6':['I','K1','K2','K3','K4','K5','K6'],'sSplit':base,'sPath':names[:13]}
    for name,group in sets.items():
        sel=[i for i in range(len(A)) if names[i%ncol] in group and G[i,i]>1.e-20]
        idx=np.ix_(sel,sel)
        e,r=spectrum(G[idx],A[idx])
        out[name]=e;out[name+'_rank']=r
    assert out['sPath']<out['sSplit']+1e-7 and out['sSplit']<out['sK2']+1e-7
    return out

def main(part):
    directory=Path('work')/part
    folder=Path('work')/(part+'_shell')
    folder.mkdir(exist_ok=True,parents=True)
    for graph in train if part=='train' else test:
        tag=graph.label()
        file=directory/(tag+'.csv')
        if not file.exists():
            print(tag,'waiting for reference',flush=True)
            continue
        z=[r for r in csv.DictReader(file.open()) if r['host']=='SlaterG']
        if float(z[0]['free_gap'])>1e-8: continue
        dst=folder/file.name
        if dst.exists():continue
        start=time.time()
        model=Model(graph)
        basis=manifold(model)
        assert len(basis)>1
        rows=[]
        for r in z:
            row=dict(graph=tag,U=int(r['U']),**shell_bench(model,basis,int(r['U']),float(r['g'])))
            for name,old in [('s0','parent'),('sK2','K2'),('sK4','K4'),('sK6','K6'),('sSplit','split2'),('sPath','path2')]:
                assert float(r['exact'])-1.e-7<=row[name]<=float(r[old])+1e-7,(tag,r['U'],name,row[name],r[old],r['exact'])
            rows.append(row)
        with dst.open('w') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys())
            w.writeheader();w.writerows(rows)
        print(tag,len(basis)**2,round(time.time()-start,2),flush=True)
        del model
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('part',choices=['train','test'])
    main(ap.parse_args().part)
