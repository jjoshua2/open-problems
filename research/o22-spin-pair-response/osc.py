import numpy as np
from scipy.special import erfc
from scipy.integrate import simpson
tau50=18.9698943
def geometry(q):
    a=4*np.pi*np.array([.65,1.,1.6,2.5,4.,6.5])/26
    w=np.array([0.5575843751195566,1.1811846438141482,1.6684659968201365,1.5747183074902131,0.15245053304233658,-2.512054280256325])
    return q**2*((w*np.pi/(312*a*a))@np.exp(-q[None]**2/(4*a[:,None])))
def S0_ideal(q,zeta):
    # scaled q (units 1/rs), spin-resolved ideal charge S0: sum_sigma (n_sigma/n) S0(q;kF_sigma)
    out=np.zeros_like(q)
    for frac in ((1+zeta)/2,(1-zeta)/2):
        if frac<=0: continue
        kF=2*np.sqrt(frac)  # sqrt(4 pi n_sigma)*rs, n=1/(pi rs^2)
        x=q/(2*kF)
        s=np.where(x<1,(2/np.pi)*(np.arcsin(np.minimum(x,1))+x*np.sqrt(np.maximum(1-x*x,0))),1.0)
        out+=frac*s
    return out
def fields(q,r,zeta,S0=None):
    if S0 is None: S0=S0_ideal(q,zeta)
    h=geometry(q); t=tau50*(r/50)**1.5
    S=1/np.sqrt(S0**-2+8*r/q**3)
    P=-2*t/(r*q)*erfc(2*np.sqrt(t)*q/r)*5/3
    Q=-r**2/t*(h/q)**2
    return S,h,P,Q
def harmonic(S,h,A):
    U=(1-1/S)/2; vals=[]
    for depth,amp in [(4,.5),(8,.5),(4,1),(8,1)]:
        W=(U+amp*A)/(1+h/8)**(2*depth)
        vals.append((W-U)**2/(1-2*W))
    v=np.array(vals)  # 00,10,01,11 (energy-like, lower better?)
    return np.array([v[0]-v[1],v[0]-v[2],-v[0]+v[1]+v[2]-v[3]])
def predict(r,zeta,variant='vertex',Smod=None):
    q=np.arange(.002,18,.002)
    S,h,P,Q=fields(q,r,zeta)
    if Smod is not None: S=Smod(q,r,zeta,S)
    f=lambda x:1+(-.75+4*x)/(1+16*x*x)
    v={'full':f(h),'one':f(S*h),'vertex':.25+(f(h)-.25)*S,'square':.25+(f(h)-.25)*S*S}[variant]
    A=P+Q*v
    H=harmonic(S,h,A)
    return np.array([simpson(H[i]*1e6*q**3/(4*r*r),x=q) for i in range(3)])
if __name__=='__main__':
    for name,r,z,meas in [('45P22',22,1,(-43.44,9.09,54.38)),('50B22',22,0,(-5.94,-35.01,52.12)),('37P10',10,1,(-104.20,-50.23,154.14))]:
        for var in ['full','one','vertex','square']:
            print(name,var,np.round(predict(r,z,var),2),'meas',meas)

def predict_kappa(r,zeta,kappa):
    q=np.arange(.002,18,.002); S,h,P,Q=fields(q,r,zeta)
    f=lambda x:1+(-.75+4*x)/(1+16*x*x); v=.25+(f(h)-.25)*S
    H=harmonic(S,h,P+kappa*Q*v)
    return np.array([simpson(H[i]*1e6*q**3/(4*r*r),x=q) for i in range(3)])
