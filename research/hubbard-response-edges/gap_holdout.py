"""New geometries. Make predictions before solving for reference labels."""
import csv,sys
from pathlib import Path
from itertools import product
import numpy as np
from analyze import save
src=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'hubbard-shell-sectors'
sys.path.insert(0,str(src.resolve()))
from models import Graph,Model,gutz,normalized
from manifold import manifold
from paths import spectrum
from controls import krylov
from cases import train,test

def designs():
    # Three new boundary/diagonal-hopping families plus two larger shapes.
    a=[Graph(3,3,bc,n,t) for bc in ['AA','AP','PP'] for n in [2,3,4] for t in [-.2,.2]]
    a+=[Graph(4,3,bc,n,t) for bc in ['AA','PP','OO'] for n in [2,3] for t in [-.3,.3]]
    a+=[Graph(lx,ly,bc,2,-.19 if (lx,ly,bc)==(4,4,'PA') else 0.) for lx,ly in [(4,4),(5,3)] for bc in ['AA','PA','PO']]
    assert len(set(a))==36 and not set(a).intersection(train+test)
    return a

def models():
    with (src/'data'/'predictions.csv').open() as f:
        tr=[r for r in csv.DictReader(f) if r['part']=='train']
    assert len(tr)==81
    with (src/'data'/'shell.csv').open() as f:
        s0={(r['graph'],int(r['U'])):float(r['s0']) for r in csv.DictReader(f) if r['part']=='train'}
    X=[];y=[]
    for r in tr:
        k=(r['graph'],int(r['U']))
        a=float(r['parent']);n=int(r['N'])
        v=float(r['K2_var'])/n
        d=max(0.,a-s0.get(k,a))/n
        X.append(inputs(v,d,float(r['free_gap'])))
        y.append(np.log((float(r['K2'])-float(r['exact']))/n))
    return {k:np.linalg.lstsq([z[k] for z in X],y,rcond=None)[0] for k in X[0]}

def inputs(v,d,gap):
    return dict(variance=[1,np.log(v)],tie=[1,np.log(v),float(gap<1.e-8)],
           gap=[1,np.log(v),float(gap<1.e-8),np.log(max(gap,.10))],
           start=[1,np.log(v),np.log1p(d/v)])

def predict(m,U,coef):
    H=m.H(U)
    sl,gap=m.slater()
    p,g=gutz(H,m.d,sl)
    b=p@(H@p)
    Q=krylov(H,p,2)
    A=Q.T@(H@Q)
    w,c=np.linalg.eigh((A+A.T)*.5)
    psi=Q@c[:,0]
    v=np.linalg.norm(H@psi-w[0]*psi)**2/m.N
    assert v>1.e-15
    s0=b;cnt=1
    if gap<1.e-8:
        orbitals=manifold(m)
        W=np.exp(-g*m.d)
        B=np.stack([normalized(np.outer(i,j).ravel()*W) for i,j in product(orbitals,repeat=2)],1)
        s0,cnt=spectrum(B.T@B,B.T@(H@B))
        assert s0<=b+1.e-8
    d=max(0.,b-s0)/m.N
    x=inputs(v,d,gap)
    pred={k:np.exp(x[k]@coef[k]) for k in x}
    pred['hybrid']=pred['start'] if gap<1.e-8 else pred['gap']
    return dict(graph=m.spec.label(),U=U,N=m.N,dim=len(p),gap_free=gap,rank=cnt,parent=b,s0=s0,K2=w[0],v=v,d=d,**pred)

def main():
    coef=models()
    print(coef,flush=True)
    cases=designs()
    rows=[]
    for g in cases:
        m=Model(g)
        rows.extend(predict(m,U,coef) for U in [3,7,13])
    save('new_forecasts.csv',rows)
    print('All forecasts saved. Solving references.',flush=True)
    for i,g in enumerate(cases):
        m=Model(g)
        for r in rows[3*i:3*i+3]:
            w,_,res=m.solve(r['U'],seed=2601,k=2)
            err=(r['K2']-w[0])/m.N
            assert err>1.e-12
            r.update(exact=w[0],err=err,residual=res)
        print(i+1,g.label(),flush=True)
    save('new_solutions.csv',rows)
    metrics=[]
    for key in ('variance','tie','gap','start','hybrid'):
        for subset in ('all','tied','closed'):
            z=[r for r in rows if subset=='all' or (subset=='tied')==(r['gap_free']<1.e-8)]
            pred=np.array([r[key] for r in z]);err=np.array([r['err'] for r in z])
            log=abs(np.log(pred/err))
            m=dict(model=key,subset=subset,n=len(z),within_factor2=int((log<=np.log(2)).sum()),
                  median_factor=np.exp(np.median(log)),mae=abs(pred-err).mean(),log_rmse=np.sqrt((log**2).mean()))
            metrics.append(m)
            print(m)
    save('new_metrics.csv',metrics)
if __name__=='__main__':main()
