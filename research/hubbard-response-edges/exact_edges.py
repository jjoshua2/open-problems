"""Full enumeration on both controls for each of the archived small finite problems."""
from pathlib import Path
import sys,csv
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'hubbard-shell-sectors'))
from cases import train,test,targets
from models import Model,gutz
from controls import krylov

def compare(m,H,U,psi,tag):
    L=m.N
    phi=psi/np.linalg.norm(psi)
    hx=H@phi
    E=hx@phi
    prob=phi**2
    # Exercise the zero-support convention. Products p h vanish at exact zeros.
    el=np.divide(hx,phi,where=phi!=0,out=np.zeros_like(phi))
    tau=1.5
    g=np.tanh((el-E)/tau)
    mu=prob@g
    var=prob@((g-mu)**2)
    C=prob@((el-E)*(g-mu))
    assert C>=tau*var-1e-11
    # Per-spin top-minus-bottom kinetic sums plus range of U*D.
    ke=np.linalg.eigvalsh(m.K)
    n=m.spec.n
    width=2*(ke[-n:].sum()-ke[:n].sum())+U*n
    safe=tau/(width+tau)
    # Enumerate the conditional expectation over one uniform valid kinetic hop.
    # d(x) for inclusion cancels 1/d(x). Avoid an edge-sized dense matrix.
    T=m.T
    signed=unsigned=0.
    for i in range(0,len(phi),8192):
        j=min(len(phi),i+8192)
        sl=slice(T.indptr[i],T.indptr[j])
        a=np.repeat(np.arange(i,j),np.diff(T.indptr[i:j+1]))
        b=T.indices[sl]
        den=prob[a]+prob[b]
        k=np.divide(phi[a]*phi[b],den,out=np.zeros_like(den),where=den>0)
        edge=-T.data[sl]*prob[a]*k*(g[b]-g[a])**2
        signed+=edge.sum()
        unsigned+=abs(edge).sum()
    out=dict(graph=m.spec.label(),U=U,host=tag,E=E/L,C=C,var_g=var,width=width)
    for name,step in [('safe',safe),('a06',.06),('a12',.12)]:
        f=1-step*g
        v=f*phi
        w=v@v
        direct=(v@(H@v)/w-E)/L
        est=(prob@((el-E)*f*f)+step**2*signed)/(w*L)
        upper=(prob@((el-E)*f*f)+step**2*unsigned)/(w*L)
        bound=(-2*step*(1-step*mu)*C+step**2*width*var)/(w*L)
        assert abs(est-direct)<2e-11 and direct<=min(upper,bound)+2e-11
        if name=='safe':assert bound<=1e-12
        out[name]=direct
        out[name+'_residual']=est-direct
        out[name+'_unsigned']=upper
        out[name+'_bound']=bound
    return out

def main():
    rows=[]
    for graph in train+test:
        m=Model(graph)
        s,_=m.slater()
        for U in targets:
            H=m.H(U)
            phi,_=gutz(H,m.d,s)
            Q=krylov(H,phi,2)
            v=Q@np.linalg.eigh(Q.T@(H@Q))[1][:,0]
            for label,p in [('SlaterG',phi),('K2',v)]:
                rows.append(compare(m,H,U,p,label))
            del H
        del m
        print(len(rows),graph.label(),flush=True)
    with open('exact_edges.csv','w',newline='') as f:
        w=csv.DictWriter(f,rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    for k in ('safe','a06','a12'):
        for label in ('SlaterG','K2'):
            a=[r for r in rows if r['host']==label]
            print(k,label,sum(t[k]<-1e-12 for t in a),sum(t[k+'_unsigned']<-1e-12 for t in a),
                  np.median([r[k] for r in a]),max(abs(r[k+'_residual']) for r in a))
if __name__=='__main__': main()
