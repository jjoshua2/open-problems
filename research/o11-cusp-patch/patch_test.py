import numpy as np
from scipy.special import erfc
rng=np.random.default_rng(20261223)
N=10; nup=5; rs=10.0; L=rs*np.sqrt(np.pi*N); Lc=L/2
ks=np.array([[0,0],[1,0],[-1,0],[0,1],[0,-1]],float)*2*np.pi/L
# eta_par horner coeffs: eta=(r-Lc)^3(c0+c1 r); choose eta(0)=0.03, eta'(0)=0.004
# eta(0)=-Lc^3 c0 ; eta'(0)=3Lc^2 c0 - Lc^3 c1
c0=-0.03/Lc**3; c1=(3*Lc**2*c0-0.004)/Lc**3
slope=3*Lc**2*c0-Lc**3*c1
def psi(x,patched):
    r=x.reshape(N,2); J=0.0; F=np.zeros((N,2))
    for i in range(N):
        for j in range(i+1,N):
            d=r[i]-r[j]; d-=L*np.round(d/L); dist=np.hypot(*d)
            same=(i<nup)==(j<nup); gamma=1/3 if same else 1.0
            a=rs*0.8
            J+=gamma*a*(1-np.exp(-dist/a)) - 0.5*np.log1p(dist/a)  # cusp slope gamma-0.5/a? adjust below
            # correction: slope at 0 = gamma -0.5/a ; add 0.5/a * a*(1-exp(-r/a))? simpler redo:
            if same:
                eta=(dist-Lc)**3*(c0+c1*dist) if dist<Lc else 0.0
                if patched:
                    cut=0.08*rs; core=dist*max(1-dist/cut,0)**3; eta-=slope*core
                e=eta*d; F[i]+=e; F[j]-=e
    # fix J cusp: add (0.5/a)*a*(1-exp) per pair approx via recount
    y=r+F; val=np.exp(J)
    for sl in (slice(0,nup),slice(nup,N)):
        ph=y[sl]@ks.T
        orb=np.column_stack([np.ones(nup),np.cos(ph[:,1]),np.sin(ph[:,1]),np.cos(ph[:,3]),np.sin(ph[:,3])])
        val*=np.linalg.det(orb)
    return val
# NOTE J slope = gamma-0.5/a ; patch test is about determinant slope change, common J cancels in diff of slopes
def logabs(x,p):
    v=psi(x,p); return np.log(abs(v)),np.sign(v)
def eloc(x,p):
    # 5-point FD laplacian of psi / psi
    h=2e-3; v0=psi(x,p); lap=0.0
    for k in range(2*N):
        vals=[]
        for s in (-2,-1,1,2):
            xx=x.copy(); xx[k]+=s*h; vals.append(psi(xx,p))
        lap+=(-vals[0]+16*vals[1]-30*v0+16*vals[2]-vals[3])/(12*h*h)
    return -0.5*lap/v0 + potential(x)
def potential(x):
    r=x.reshape(N,2); alpha=5.0/L; V=0.0
    # real space erfc, images -1..1
    for i in range(N):
        for j in range(N):
            if i==j: continue
            d0=r[i]-r[j]
            for mx in (-1,0,1):
                for my in (-1,0,1):
                    d=d0+L*np.array([mx,my]); dist=np.hypot(*d)
                    if dist>1e-12: V+=0.5*erfc(alpha*dist)/dist
    # reciprocal
    for mx in range(-6,7):
        for my in range(-6,7):
            if mx==my==0: continue
            G=2*np.pi/L*np.array([mx,my]); g=np.hypot(*G)
            rho=np.sum(np.exp(1j*(r@G)))
            V+= (2*np.pi/(L*L)) * np.exp(-g*g/(4*alpha*alpha))/g * (abs(rho)**2-N) *0.5
    V+= -N*alpha/np.sqrt(np.pi) - N*np.pi/(2*L*L*alpha*alpha)  # self + background approx (2D Ewald consts)
    return V
def sample(patched,nchain=8,sweeps=900):
    chains=[]
    for c in range(nchain):
        x=rng.uniform(0,L,2*N); la,_=logabs(x,patched); acc=0; tot=0; out=[]
        for s in range(sweeps):
            for i in range(N):
                xx=x.copy(); xx[2*i:2*i+2]+=rng.normal(0,rs*0.35,2); xx%=L
                la2,_=logabs(xx,patched); tot+=1
                if np.log(rng.uniform())<2*(la2-la): x,la=xx,la2; acc+=1
            if s>=300 and s%3==0: out.append(x.copy())
        chains.append(np.array(out)); print('chain',c,'patched',patched,'acc',acc/tot,flush=True)
    return chains
def energies(chains,p):
    return [np.array([eloc(x,p) for x in ch]) for ch in chains]
def summ(es):
    m=np.array([e.mean() for e in es]); return m.mean(), m.std(ddof=1)/np.sqrt(len(m))
# contact slopes: forced pair 0-1 parallel, extrapolate d log|psi|/dr -1/r
def contact(patched):
    slopes=[]
    for trial in range(12):
        x=rng.uniform(0,L,2*N); cen=x[0:2].copy()
        vals=[]
        for rad in (0.02,0.04,0.08):
            xx=x.copy(); xx[0:2]=cen+np.array([rad/2,0]); xx[2:4]=cen-np.array([rad/2,0])
            la,_=logabs(xx,patched); vals.append(la-np.log(rad))
        # slope approx derivative at 0 via fit vals = a+b r
        b=np.polyfit([0.02,0.04,0.08],vals,1)[0]; slopes.append(b)
    return np.mean(slopes),np.std(slopes)/np.sqrt(len(slopes))
print('L',L,'c0 c1 slope',c0,c1,slope)
print('contact slope unpatched (target gamma-0.5/a=0.271)',contact(False))
print('contact slope patched',contact(True))
res={}
for p in (False,True):
    ch=sample(p); es=energies(ch,p); res[p]=(ch,es); print('E patched',p,summ(es),'uHa/e',summ(es)[0]/N*1e6, summ(es)[1]/N*1e6,flush=True)
# paired reweight on unpatched chains
ch,es=res[False]; diffs=[]
for c in range(len(ch)):
    w=np.array([np.exp(2*(logabs(x,True)[0]-logabs(x,False)[0])) for x in ch[c]])
    ep=np.array([eloc(x,True) for x in ch[c]])
    diffs.append(np.sum(w*ep)/np.sum(w)-es[c].mean()); print('paired chain',c,diffs[-1]/N*1e6,'ESS',w.sum()**2/np.sum(w*w)/len(w))
d=np.array(diffs); print('paired diff uHa/e',d.mean()/N*1e6, d.std(ddof=1)/np.sqrt(len(d))/N*1e6)
