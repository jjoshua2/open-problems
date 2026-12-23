"""O-03: vary imposed spin-winding wavevector independently of system size.

Exact total-spin-zero projection of a bare winding theta_i = q.y_i on matched
parent configurations (jittered triangular crystal / uniform fluid), using the
sphere-quadrature identity in library/formulas/singlet-projection-energy.md
(research-index). Own implementation; validated against matching enumeration
at N<=10 (see validate()).
Scaled coordinates y=x/rs, area per electron pi, rs=32 for cost conversion.
eta = 4 rs^2 dE/(5e5 q^2), dE = K <T>/<W>, K=5e5/(N rs^2) uHa/e.
S_s(k)/N = <Speak(k)>/<W>/(3N^2) with Speak as in spinsector/deep.py spin().
"""
import numpy as np, math, json, os, time
from scipy.special import roots_jacobi

RS=32.0
def sphere_points(N):
    na=N//4+1; nphi=N//2+1
    x,w=roots_jacobi(na,0.0,-0.5); a=np.sqrt((x+1)/2); wa=w*2**-1.5
    phi=np.pi*np.arange(nphi)/nphi
    pts=[];wts=[]
    for ai,wai in zip(a,wa):
        r=math.sqrt(max(0.0,1-ai*ai))
        for ph in phi:
            pts.append((ai,r*math.cos(ph),r*math.sin(ph))); wts.append(wai/nphi)
    return np.array(pts),np.array(wts)

def eval_theta(theta,q2,spin_phases=()):
    """theta (C,N) imposed angles; bare winding Jacobian DD^T=q2 I.
    spin_phases: list of (C,N) phase arrays phi_i=k.y_i for S_s(k).
    Returns W,T,S0num, [Speak_num per spin phase]."""
    C,N=theta.shape
    A,Wts=sphere_points(N); beta=1/(N+1)
    mN=math.gamma(N/2+1.5)/(math.gamma(1.5)*math.gamma(N/2+2))
    nout=3+len(spin_phases)
    out=[np.zeros(C) for _ in range(nout)]
    cchunk=20 if N<=64 else 8
    pchunk=600
    for s in range(0,C,cchunk):
        th=theta[s:s+cchunk]; c=len(th)
        S=np.sin(th); Co=np.cos(th)
        acc=[np.zeros(c,dtype=complex) for _ in range(nout)]
        # spin phase exponentials per k
        eks=[np.exp(1j*sp[s:s+cchunk]) for sp in spin_phases]
        rhos=[np.sum(ek,axis=1) for ek in eks]
        eth=np.exp(1j*th)
        for ps in range(0,len(A),pchunk):
            Ap=A[ps:ps+pchunk]; wp=Wts[ps:ps+pchunk]
            Ai=Ap[:,0,None,None]+1j*(Ap[:,1,None,None]*S[None]+Ap[:,2,None,None]*Co[None])
            L=np.prod(Ai,axis=2); p=1/Ai
            v=p*(Ap[:,1,None,None]*Co[None]-Ap[:,2,None,None]*S[None])
            bracket=q2*(np.sum(p*p,axis=2)-np.sum(v*v,axis=2))
            P0=np.sum(p,axis=2)
            Pth=np.einsum('pci,ci->pc',p,eth); Pmth=np.einsum('pci,ci->pc',p,np.conj(eth))
            S10=N*N+2*N-(1+beta)*(P0*P0-Pth*Pmth)
            vals=[L,L*bracket/4,L*S10]
            for ek,rho in zip(eks,rhos):
                P1=np.einsum('pci,ci->pc',p,ek); Pm1=np.einsum('pci,ci->pc',p,np.conj(ek))
                Pp=np.einsum('pci,ci->pc',p,ek*eth); Pmp=np.einsum('pci,ci->pc',p,np.conj(ek*eth))
                Pmm=np.einsum('pci,ci->pc',p,ek*np.conj(eth)); Pmmm=np.einsum('pci,ci->pc',p,np.conj(ek*np.conj(eth)))
                S1=(np.abs(rho)**2)[None]+2*N-(1+beta)*(P1*Pm1-0.5*(Pp*Pmp+Pmm*Pmmm))
                vals.append(L*S1)
            for k,val in enumerate(vals):
                acc[k]+=np.einsum('p,pc->c',wp,val)
        for k in range(nout):
            out[k][s:s+cchunk]=mN*acc[k].real
    return out

def jack_ratio(num,den,scale=1.0,nblocks=20):
    """ratio mean(num)/mean(den)*scale with delete-block jackknife SE."""
    C=len(num); idx=np.array_split(np.arange(C),nblocks)
    est=num.mean()/den.mean()*scale
    jk=[]
    for b in idx:
        mask=np.ones(C,bool); mask[b]=False
        jk.append(num[mask].mean()/den[mask].mean()*scale)
    jk=np.array(jk); se=math.sqrt((nblocks-1)*np.sum((jk-jk.mean())**2))
    return float(est),float(se)

def tri_cell(n):
    s=math.sqrt(2*math.pi/math.sqrt(3))
    a1=np.array([s,0.]); a2=np.array([s/2,s*math.sqrt(3)/2])
    R=np.array([i*a1+j*a2 for i in range(n) for j in range(n)])
    B=2*np.pi*np.linalg.inv(np.column_stack([n*a1,n*a2])).T
    return R,a1,a2,B[:,0],B[:,1]

def summarize(W,T,Sp,S0,N,q):
    q2=q*q
    eta,eta_se=jack_ratio(T,W,4/(N*q2))
    dE,dE_se=jack_ratio(T,W,5e5/(N*RS**2))
    ss,ss_se=jack_ratio(Sp,W,1/(3*N*N))
    return dict(N=N,q=float(q),eta=eta,eta_se=eta_se,dE_uHa_e=dE,dE_se=dE_se,
                Ss_over_N=ss,Ss_se=ss_se,S0_over_W=float(S0.mean()/W.mean()),
                W_mean=float(W.mean()),ess_W=float(W.mean()**2/np.mean(W**2)))

def validate():
    rng=np.random.default_rng(3); worst=0.0
    for N in [4,6,8,10]:
        th=rng.uniform(0,2*np.pi,size=(5,N)); q=0.7
        W,T,S0,Sp=eval_theta(th,q*q,spin_phases=[th])
        # matching enumeration
        def rec(rem):
            if not rem: yield []
            else:
                i=rem[0]
                for k in range(1,len(rem)):
                    j=rem[k]
                    for r in rec(rem[1:k]+rem[k+1:]): yield [(i,j)]+r
        for c in range(5):
            Wm=Tm=0.0
            for M in rec(list(range(N))):
                f=np.prod([math.sin((th[c,j]-th[c,i])/2) for i,j in M]); df=np.zeros(N)
                for i,j in M:
                    sn=math.sin((th[c,j]-th[c,i])/2); cs=math.cos((th[c,j]-th[c,i])/2)
                    if abs(sn)>1e-14: df[j]+=f*0.5*cs/sn; df[i]-=f*0.5*cs/sn
                Wm+=f*f; Tm+=q*q*np.sum(df*df)
            fac=math.factorial(N//2+1)
            worst=max(worst,abs(W[c]-Wm/fac),abs(T[c]-Tm/fac),abs(S0[c]/W[c]))
    return worst

def main():
    quick=os.environ.get('O03_QUICK')=='1'
    rng=np.random.default_rng(20261223)
    res=dict(validate_worst_abs=validate(),rs=RS,seed=20261223,sections={})
    print('validate worst',res['validate_worst_abs'],flush=True)
    # A/B: N=64, m scan, matched configs
    n=8; N=64; C=100 if quick else 800
    R,a1,a2,b1,b2=tri_cell(n)
    pos_tri=R[None]+rng.normal(scale=0.15,size=(C,N,2))
    frac=rng.uniform(size=(C,N,2)); pos_uni=frac[:,:,0:1]*(n*a1)+frac[:,:,1:2]*(n*a2)
    for name,pos in [('tri_jitter015',pos_tri),('uniform',pos_uni)]:
        phase=pos@b1; rows=[]
        for m in [1,2,3,4,5,6]:
            th=(m*phase)%(2*np.pi); q=m*np.linalg.norm(b1)
            spin=[(k*phase)%(2*np.pi) for k in range(0,7)] if m in (1,2,3) else [th]
            out=eval_theta(th,q*q,spin_phases=spin)
            W,T,S0=out[0],out[1],out[2]
            sp_imposed=out[3+m] if m in (1,2,3) else out[3]
            row=summarize(W,T,sp_imposed,S0,N,q); row['m']=m; row['configs']=C
            if m in (1,2,3):
                row['Ss_k_over_N']=[jack_ratio(out[3+k],W,1/(3*N*N))[0] for k in range(7)]
                row['Ss_k_se']=[jack_ratio(out[3+k],W,1/(3*N*N))[1] for k in range(7)]
            rows.append(row); print(name,row,flush=True)
        res['sections'][name+'_N64_mscan']=rows
    # C: fixed physical q vs qmin across N (tri jitter)
    rows=[]
    for n,Cn in [(4,800),(8,800),(12,400),(16,160)]:
        if quick: Cn=40
        N=n*n; R,a1,a2,b1,b2=tri_cell(n)
        pos=R[None]+rng.normal(scale=0.15,size=(Cn,N,2)); phase=pos@b1
        for label,m in [('qmin',1),('fixed_q',n//4)]:
            th=(m*phase)%(2*np.pi); q=m*np.linalg.norm(b1)
            W,T,S0,Sp=eval_theta(th,q*q,spin_phases=[th])
            row=summarize(W,T,Sp,S0,N,q); row.update(n=n,m=m,kind=label,configs=Cn)
            rows.append(row); print('scaling',row,flush=True)
    res['sections']['scaling_tri_jitter015']=rows
    # D: sigma scan at m=1 (generic) and m=4 (commensurate collinear at sigma=0)
    n=8;N=64;C=100 if quick else 400
    R,a1,a2,b1,b2=tri_cell(n); base=rng.normal(size=(C,N,2)); rows=[]
    for sigma in [0.0,0.05,0.1,0.15,0.25,0.4]:
        pos=R[None]+sigma*base; phase=pos@b1
        for m in [1,4]:
            th=(m*phase)%(2*np.pi); q=m*np.linalg.norm(b1)
            W,T,S0,Sp=eval_theta(th,q*q,spin_phases=[th])
            row=summarize(W,T,Sp,S0,N,q); row.update(sigma=sigma,m=m,configs=C)
            rows.append(row); print('sigma',row,flush=True)
    res['sections']['sigma_scan_N64']=rows
    out=os.path.join(os.path.dirname(os.path.abspath(__file__)),'results.json')
    json.dump(res,open(out,'w'),indent=1); print('wrote',out)

if __name__=='__main__':
    main()
