"""Select one combination in the tied manifold, then reuse one path coefficient set."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from manifold import *
from paths import project,subset
def contracted(part):
    src=Path('work')/part
    dst=Path('work')/(part+'_contract')
    dst.mkdir(exist_ok=True,parents=True)
    for graph in train if part=='train' else test:
        file=src/(graph.label()+'.csv')
        if not file.exists() or (dst/file.name).exists(): continue
        z=[r for r in csv.DictReader(file.open()) if r['host']=='SlaterG']
        if float(z[0]['free_gap'])>1.e-8:continue
        m=Model(graph); orb=manifold(m)
        raw=np.column_stack([np.outer(a,b).ravel() for a,b in product(orb,repeat=2)])
        rows=[]
        for r in z:
            u,g=int(r['U']),float(r['g'])
            H=m.H(u)
            Y=np.exp(-g*m.d[:,None])*raw
            G,A,_=project(H,Y)
            import scipy.linalg as la
            w,c=la.eigh(A,G)
            # deterministic projection of the single reference into a tie if possible
            C=c[:,w-w[0]<1.e-9]
            q=Y@C
            a=m.slater()[0]*np.exp(-g*m.d)
            coeff=q.T@a
            p=normalized(q@coeff) if np.linalg.norm(coeff)>1.e-8 else q[:,0]
            B=path_vectors(m,p)
            G,A,V=project(H,np.column_stack(list(B.values())))
            ep,_=subset(resolved,list(B),G,A,V)
            es,_=subset(base,list(B),G,A,V)
            Q=krylov(H,p,6)
            T=Q.T@(H@Q)
            k=lambda j: np.linalg.eigvalsh(T[:j+1,:j+1])[0]
            rows.append(dict(graph=graph.label(),U=u,c0=w[0],cdeg=C.shape[1],cK2=k(2),cK4=k(4),cK6=k(6),cSplit=es,cPath=ep))
        with (dst/file.name).open('w') as f:
            wri=csv.DictWriter(f,fieldnames=rows[0].keys());wri.writeheader();wri.writerows(rows)
        print(graph.label(),flush=True)
        del m
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('part',choices=['train','test'])
    contracted(ap.parse_args().part)
