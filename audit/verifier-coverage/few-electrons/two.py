"""Two valence electrons around one nucleus, singlet S: psi = sum_l F_l(r1, r2) P_l(cos). Radial functions: the levels below a cutoff of one
electron with angular momentum l, in B-splines. Every energy is an upper bound."""
import sys,json,time; sys.path.insert(0,'path/to/verifier')
import numpy as np, scipy.linalg as sl
from scipy.interpolate import BSpline
from numpy.polynomial import legendre as Lg
from qrec_verify import atoms as A, ecp as E, instance as I


def w3j2(l,k,m):
    """The square of the 3j symbol (l k m; 0 0 0): half the integral of three Legendre polynomials."""
    x,w=Lg.leggauss(40); p=lambda n: Lg.legval(x,[0]*n+[1]); return 0.5*float(np.sum(w*p(l)*p(k)*p(m)))


def solve(mol, L, m, cells=None, R=None, deg=7, q=14, first=None):
    t=dict(getattr(mol,"potentials",())).get(0); z=float(mol.charges[0]); cells=cells or m-deg+2; R=R or (25.0/(z-1) if t is None else 28.0)
    b=np.concatenate([[0],np.geomspace(first or (0.15/z if t is None else 0.12),R,cells)]); kn=np.concatenate([[0]*deg,b,[R]*deg]); nb=len(kn)-deg-1
    gx,gw=Lg.leggauss(q); hi=b[1:]; h=np.diff(b)/2; r=b[:-1,None]+h[:,None]*(1+gx); w=h[:,None]*gw; rf,wf=r.ravel(),w.ravel(); nc=len(hi)
    f=[BSpline(kn,np.eye(nb)[i],deg) for i in range(1,nb-1)]; B=np.array([g(rf) for g in f]); D=np.array([g.derivative()(rf) for g in f])
    v=-z/rf+(E._radial(t['channels']['local'],rf,np) if t else 0); field,al=None,0
    if t and 'polarization' in t:
        al,wd=t['polarization']; field=(1-np.exp(-(rf/wd)**2))**2/rf**2; v=v-al/2*field**2
    S=(B*wf)@B.T; orb,lev=[],[]
    for l in range(L+1):
        u=v+l*(l+1)/2/rf**2+(E._radial(t['channels'].get(str(l),[]),rf,np) if t else 0)
        e,C=sl.eigh((D*wf*.5)@D.T+(B*wf*u)@B.T,S); orb.append(C[:,:m].T@B); lev.append(e[:m])
    P=np.linalg.inv(Lg.legvander(gx,q-1)); J=np.array([Lg.legval(gx,Lg.legint(np.eye(q)[k],lbnd=-1)) for k in range(q)]).T@P
    ug=(1+gx)/2
    def half(rho,k):                    # the r2 < r1 half of 1 / r12's multipole k, as a function of r1
        c=rho.reshape(len(rho),nc,q); s=(r/hi[:,None])**k
        inner=np.einsum('pcg,xg->pcx',c*s,J)*h[None,:,None]; tot=(c*s*w).sum(-1); Y=np.zeros_like(c); acc=np.zeros(len(rho))
        M=np.einsum('u,xuk->xk',gw/2*ug**k,Lg.legvander((2*np.outer(ug,ug)-1).ravel(),q-1).reshape(q,q,q))@P
        Y[:,0]=c[:,0]@M.T
        for i in range(1,nc):
            acc=(acc+tot[:,i-1])*(hi[i-1]/hi[i])**k; Y[:,i]=(acc[:,None]+inner[:,i])*(hi[i]/r[i])**k/r[i]
        return Y.reshape(len(rho),-1)
    H=np.zeros(((L+1)*m*m,)*2)
    for l in range(L+1):
        H[l*m*m:(l+1)*m*m,l*m*m:(l+1)*m*m]+=np.diag((lev[l][:,None]+lev[l][None]).ravel())
        for n in range(l+1):
            rho=(orb[l][:,None]*orb[n][None]).reshape(m*m,-1); W=0
            for k in range(l-n,l+n+1,2):
                a=np.sqrt((2*l+1)*(2*n+1))*w3j2(l,k,n); G=(rho*wf)@half(rho,k).T; W=W+a*(G+G.T)
                if k==1 and field is not None: F=(rho*wf*field).sum(1); W=W-al*a*np.outer(F,F)
            W=W.reshape(m,m,m,m).transpose(0,2,1,3).reshape(m*m,m*m)         # (i i')(j j') -> (i j)(i' j')
            H[l*m*m:(l+1)*m*m,n*m*m:(n+1)*m*m]+=W
            if n<l: H[n*m*m:(n+1)*m*m,l*m*m:(l+1)*m*m]+=W.T
    out=[]
    for j in range(L+1):
        N=(j+1)*m*m; e,c=sl.eigh(H[:N,:N],subset_by_index=[0,0]); out.append(e[0])
    return out,c[:,0].reshape(L+1,m,m),orb,rf


if __name__=='__main__':
    for name in sys.argv[3:]:
        d=I.load(name); t=time.time(); es,*_=solve(A.molecule_of(d),int(sys.argv[1]),int(sys.argv[2])); L=len(es)-1
        d1,d0=es[-1]-es[-2],es[-2]-es[-3]; tail=d1*sum(((L+.5)/(l+.5))**4 for l in range(L+1,4000))
        print(name,[round(float(x),7) for x in es],'limit about',round(es[-1]+tail,6),[(r['energy'],r['sigma']) for r in d['rows']],round(time.time()-t),'s',flush=True)
