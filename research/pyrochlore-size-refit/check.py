"""Independent determinant evaluation and complete exchange replay.
Formula for W follows the submitted state.py at 60ea2a54. No pivot updates.
"""
import numpy as np
from sample import load
import json, time, sys

def evaluate(z,i,j,g,x):
    n=len(x)
    f,K=z['f'],z['K']
    up,dn=np.where(x>0)[0],np.where(x<0)[0]
    D=f[up][:,dn]
    sign,log=np.linalg.slogdet(D)
    sign*=(-1)**int(up.sum())
    B=np.linalg.inv(D)
    Fu=f[up][:,up]
    X=f[dn][:,dn]@B
    M=np.array([[X,f[dn][:,up]-X@Fu],[-B,B@Fu]])
    P=M[0,0]*M[1,1]-M[0,1]*M[1,0]
    kk,kd,ku=K[dn][:,up],K[dn][:,dn],K[up][:,up]
    G=-.5*kk
    h=G*P
    field=K@x
    diag=.125*x@field
    E=h.sum()+diag
    R=(h*h).sum()
    C=G*np.array([[M[1,1],-M[1,0]],[-M[0,1],M[0,0]]])
    Y=np.einsum("abqp,acqi->bcpi",C,M,optimize=True)
    Z=G.T@P
    W=(Z*Z.T).sum()-(Y*Y.transpose(1,0,3,2)).sum()
    d=-.5*(field[up][None,:]-field[dn][:,None]+2*kk)
    W+=(G*(P*d+.5*(kd@P+P@ku)-.5*kk)).sum()
    u,v=E-z['m'],W-z['w']
    a=1/(1+(R/z['q'])**2+(v/z['k'])**2)
    s=z['s']/(1+1e-10*(R/z['q'])**2)
    A=-z['t']*u+s*v
    F=np.exp(min(300,a*A))*(1+(1-a)*(A+s*u*u))
    val=np.zeros((n,n))
    val[np.ix_(dn,up)]=-.5*P
    bonds=.25*x[i]*x[j]+val[i,j]+val[j,i]
    poly=np.array([1,u,v+u*u])
    d=(diag+n/6)/4
    features=np.r_[F,poly,np.bincount(g,bonds,minlength=12),d*poly,d**2*poly,d**3*poly]
    return sign,log,features,diag

def check(n,label):
    z,i,j,g,_=load(n)
    pack=np.load(label+str(n)+'.npz')
    data=pack['xy'].reshape(-1,52)
    spins=pack['xs'].reshape(-1,n)
    rows=[0,len(spins)//2,len(spins)-1,data[:,50].argmax(),np.argmin(abs(data[:,0]))]
    if label.startswith('test'):
        co=json.load(open(f'fit{n}.json'))['coefficients']['extended']
        y=data[:,25:50]@co
        x=data[:,:25]@co
        rows.extend([np.argmax(abs(x*(y+n*.495*x))),np.argmax(abs(y+n*.495*x))])
    report=[]
    for r in sorted(set(map(int,rows))):
        x=spins[r]
        sign,log,f,d=evaluate(z,i,j,g,x)
        act=f*d
        for a,b in zip(i,j):
            if x[a]==x[b]: continue
            y=x.copy()
            y[a]*=-1
            y[b]*=-1
            s,l,v,_=evaluate(z,i,j,g,y)
            act+=.5*sign*s*np.exp(l-log)*v
        ref=np.r_[f,act]/data[r,-1]
        err=abs(data[r,:50]-ref)/(1+abs(ref))
        report.append(dict(row=r,spin=''.join('+' if a>0 else '-' for a in x),
                           R=data[r,50],worstX=err[:25].max(),worstY=err[25:].max()))
    print(label,n,max(a['worstX'] for a in report),max(a['worstY'] for a in report),flush=True)
    return report
if __name__=='__main__':
    start=time.process_time()
    info={label+str(n):check(n,label) for label in sys.argv[1:] for n in [96,108]}
    info['cpu']=time.process_time()-start
    json.dump(info,open('checks-'+sys.argv[1]+'.json','w'),indent=1)
    assert max(a[key] for k,v in info.items() if k!='cpu' for a in v for key in ['worstX','worstY'])<1.e-5
