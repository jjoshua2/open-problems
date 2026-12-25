import numpy as np
def coeffs_u(free,Lc): return np.concatenate([[free[0]],[(3*Lc**2*free[0]-1/3)/Lc**3],free[1:8]])
def poly(s,c,Lc): return np.where(s<Lc,(s-Lc)**3*np.polyval(c[::-1],s),0.0)
def scale(src,Ns,RSs,Nt,RSt,ef,cf):
    Lcs=np.sqrt(Ns*np.pi)*RSs/2; Lct=np.sqrt(Nt*np.pi)*RSt/2
    cu=coeffs_u(src[:8],Lcs); ce=src[8:16]
    r=np.concatenate([np.linspace(0.01,10,100),np.linspace(10,Lct*0.999,800)])
    u_t=(RSt/RSs)*poly(r*RSs/RSt,cu,Lcs); eta_t=poly(r*RSs/RSt,ce,Lcs)
    x=r/Lct; w=1/(1+(r/200)**2)
    basis_u=[(x-1)**3*(1+3*x)]+[(x-1)**3*x**(l+1) for l in range(1,8)]
    const=(r-Lct)**3*(-1/(3*Lct**3))*r; A=np.array(basis_u).T
    b,*_=np.linalg.lstsq(A*w[:,None],(u_t-const)*w,rcond=None)
    sol=np.array([b[0]/Lct**3]+[b[l]/Lct**(l+4) for l in range(1,8)])
    Ae=np.array([(x-1)**3*x**l for l in range(8)]).T
    be,*_=np.linalg.lstsq(Ae*w[:,None],eta_t*w,rcond=None)
    sole=np.array([be[l]/Lct**(l+3) for l in range(8)])
    print('uerr',np.max(np.abs(A@b+const-u_t)),'etaerr',np.max(np.abs(Ae@be-eta_t)))
    return np.concatenate([sol,sole*ef,src[16:24],src[24:49]*cf,[0.5]])
# A: 57p30 ext49 density scaled
src=np.loadtxt('/home/hatch/workspace/qmbl-refit-57p30-ext49-muse/params-r3.txt')[:49]
np.savetxt('seedA.txt',scale(src,57,30,57,75,1,1)[None,:],fmt='%.17g')
# B: 69p75 ext49 final params? find candparams/params-r4
import os
for p in ['params-r4.txt','candparams.txt']:
    q='/home/hatch/workspace/qmbl-refit-69p75-ext49-muse/'+p
    if os.path.exists(q): print('69src',p); src=np.loadtxt(q)[:49]; break
np.savetxt('seedB.txt',scale(src,69,75,57,75,69/57,57/69)[None,:],fmt='%.17g')
np.savetxt('seedC.txt',scale(src,69,75,57,75,1,1)[None,:],fmt='%.17g')
