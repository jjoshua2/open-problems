# energy the Laplacian form misses because the minimum-image radial terms have a kink at the cell edge: python3 kink.py CELL COEF|pack   (uHa per electron, pair density 1)
import sys,numpy as np,eg
from scipy.special import erf
name=sys.argv[1]; g=eg.load(name); c,eta=eg.coefs(g,name,sys.argv[2]); t=np.pi*26*2500/(2*5382.305237705831)*(g.rs/50)**1.5; L=g.L
def df(r,w): return (2/np.pi**.5/w*np.exp(-r*r/w/w)-erf(r/w)/r)/r
y=np.linspace(-L/2,L/2,4001); r=np.hypot(L/2,y); wt=4*t**.5; tot=0; np_=g.n*(g.n-1)/2
T=lambda f1:1e6/g.n*np_*2*np.trapezoid(f1*(L/2)/r*2,y)/L**2
P=T(-t*c[33]*(df(r,wt)-df(r,L/8))); out=[]
for p,a in zip(eg.PW,c[37:eg.NL]): out.append(T(-a*p*t*(df(r,4*(p*t)**.5)-df(r,wt))))
x=L/2/eg.g_Lc if hasattr(eg,'g_Lc') else 0
print(name,'missed: soft Coulomb %.4f, W terms'%P,dict(zip(eg.PW.tolist(),np.round(out,3).tolist())),'total %.3f'%(P+sum(out)),'cutoff inside the cell:',g.Lc<=L/2)
