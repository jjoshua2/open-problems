import numpy as np,sys,eg
from ana import load,groups
g=eg.load(sys.argv[1]); c,eta=eg.coefs(g,sys.argv[1],sys.argv[2]); A=load(sys.argv[3:]); u=1e6/g.n
E=u*(A['V']-.5*(A['l']@c+(A['G'].reshape(-1,eg.NF)@c).reshape(-1,eg.NF)@c)); e=E-E.mean(); O=A['oe']-A['oe'].mean(0); d=A['dEe']; n=len(E)
# per-parameter optimum of the linear method: gain = g^2/(4 h), h curvature
for k in np.flatnonzero(g.mask()):
    x=2*e*O[:,k]+d[:,k]; gr=x.mean(); s=(2*e*O[:,k]).std()/n**.5; h=(O[:,k]*d[:,k]).mean()+(O[:,k]**2*e).mean(); g0=2*(e*O[:,k]).mean(); print(k,'grad z %.1f'%(g0/s),'single-parameter gain %.2f'%(g0*g0/4/h if h>0 else np.nan),'curv %.1f'%h)
