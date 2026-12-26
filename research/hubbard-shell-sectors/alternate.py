"""Retrospective controls. Give individual product determinants a tie-breaking search,
and retain one spin-exchange parity winner each before a two-hop evaluation.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import csv
from pathlib import Path
import numpy as np
import scipy.linalg as la
from models import Model,gutz,normalized
from controls import krylov,energy
from manifold import manifold
from paths import path_vectors,project,subset,resolved
from cases import train,test
def path_e(m,H,p):
    B=path_vectors(m,p)
    return subset(resolved,list(B),*project(H,np.column_stack(list(B.values()))))[0]
def run(part):
    src=Path('work')/part
    out=Path('work')/(part+'_alt')
    out.mkdir(exist_ok=True,parents=True)
    for graph in train if part=='train' else test:
        file=src/(graph.label()+'.csv')
        if (out/file.name).exists(): continue
        z=[r for r in csv.DictReader(file.open()) if r['host']=='SlaterG']
        if float(z[0]['free_gap'])>1.e-8:continue
        m=Model(graph); orb=manifold(m)
        rows=[]
        for r in z:
            u=int(r['U']);H=m.H(u)
            record=dict(graph=graph.label(),U=u)
            # Search both spin choices, allowing unequal orbitals. Refit g for
            # each individual product. Spin exchange relates (i,j) and (j,i).
            prod=[]
            for i,a in enumerate(orb):
                for j in range(i+1):
                    p,_=gutz(H,m.d,np.outer(a,orb[j]).ravel())
                    Q=krylov(H,p,6)
                    prod.append([energy(H,Q[:,:3]),energy(H,Q),path_e(m,H,p)])
            record.update(zip(['best_product_K2','best_product_K6','best_product_Path'],np.min(prod,axis=0)))
            for parity,name in [(1,'even'),(-1,'odd')]:
                B=[]
                for i,a in enumerate(orb):
                    for j in range(i+int(parity==1)):
                        phi=np.outer(a,orb[j])
                        B.append((phi+parity*phi.T).ravel())
                X=np.column_stack(B)*np.exp(-float(r['g'])*m.d[:,None])
                G,A,_=project(H,X)
                w,C=la.eigh(A,G)
                # Resolve a tie by projecting a fixed random combination.
                selected=C[:,w-w[0]<1.e-9]
                vec=selected@(selected.T@np.random.default_rng(449).normal(size=len(w)))
                p=normalized(X@vec)
                record[name+'_base']=w[0]
                record[name+'_Path']=path_e(m,H,p)
                Q=krylov(H,p,6)
                record[name+'_K6']=energy(H,Q)
            rows.append(record)
        with (out/file.name).open('w') as f:
            wr=csv.DictWriter(f,fieldnames=rows[0].keys())
            wr.writeheader();wr.writerows(rows)
        print(graph.label(),flush=True)
        del m
if __name__=='__main__':
    for part in ['test','train']:run(part)
