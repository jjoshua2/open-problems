"""Referee program 10: sharper test of steps 4 to 6 on explicit configurations:
W(R) >= N*floor + sum_{i<j,R}(D-P)(r_ij+R) + (N/2) sum_{R!=0}(D-P)(R)   (the last line of the proof before D>=P is used).
Random, clustered (several electrons within one averaging radius) and crystal configurations, then minimisation of the slack.
usage: ref_closure.py seconds_per_certificate [certs/rs10.json ...]"""
import sys,math,time,glob
import numpy as np
from scipy.special import erfc
from scipy.optimize import minimize
sys.path.insert(0,"/home/user/open-problems/research/proved-bounds/dilute-gas/breaker")
from ref_local import Local,cell,lattice,crystal,pi
D_="/home/user/open-problems/research/proved-bounds/dilute-gas/"
class Cl(Local):
    def setup(s,fac=1.0):
        c=s.c; a,b,p,o=(np.array(c[k]) for k in ("a","b","p","o")); s.fac=fac
        if s.dim==3: g=(a[:,None]*b/(a[:,None]+b)).ravel(); s.S=[(math.sqrt(4*pi)*(p[:,None]*o).ravel()*(g/pi)**1.5,g)]; s.c1=s.eps*s.n*s.L0*fac
        else: l,cc,t,d=(np.array(c[k]) for k in ("l","c","t","d")); s.S=[(l*4*cc*cc/pi,cc),(t*d/pi,d)]; s.c1=2*s.eps*s.n*t.sum()*fac
    def DmP(s,r):
        c=s.c; T,pw,H,M=c["tau"],c["pw"],c["eta"],c["mu"]; r2=r*r; D=(s.pp*erfc(np.sqrt(s.al)*r[:,None])).sum(1)/r; u=(r/T)**pw; e1=(1-H)*np.exp(-u); e2=H*np.exp(-M*r2); kb=e1+e2; g=1/np.sqrt(1+kb)
        if s.dim==3: L=(s.S[0][0]*np.exp(-s.S[0][1]*r2[:,None])).sum(1)
        else: x=s.S[0][1]*r2[:,None]; L=(s.S[0][0]*(1-x)*np.exp(-x)).sum(1)+(s.S[1][0]*np.exp(-s.S[1][1]*r2[:,None])).sum(1)
        lap=e1/r2*(pw*pw*u*u-pw*(pw-1)*u-(s.dim-1)*pw*u)+e2*(4*M*M*r2-2*s.dim*M); return D-s.c1*(1-g)-s.eps*g*np.maximum(L,0)-s.eps**2/4*np.maximum(lap,0)/(1+kb)
    def slack(s,x):
        r=np.sqrt((s.R**2).sum(1)); e=s.N/2*s.DmP(r[r>1e-9]).sum()
        for i in range(s.N):
            for j in range(i): d=x[i]-x[j]; f=d@s.Ai; d=(f-np.round(f))@s.A; e+=s.DmP(np.sqrt(((d+s.R)**2).sum(1))).sum()
        return (s.W(x)-s.N*s.floor-e)/s.N
def main(sec):
    rng=np.random.default_rng(77); files=[D_+f for f in ("certs/rs10.json","certs/rs30.json","certs/rs100.json","certs/rs200.json","certs2d/rs10.json","certs2d/rs30.json","certs2d/rs75.json")]
    if len(sys.argv)>2: files=[D_+f for f in sys.argv[2:]]
    for f in files:
        dim=2 if "2d" in f else 3; lats=("sc","bcc","fcc","rect-3x3x2") if dim==3 else ("square","triangular"); t0=time.time(); lo={}
        def note(k,v): lo[k]=min(lo.get(k,9),v)
        for lat,k,m in ([("sc","bcc",1),("sc","fcc",1),("bcc","sc",2)] if dim==3 else [("square","sq",2),("triangular","tri",3)]): x=crystal(lat,k,m); L=Cl(f,cell(lat,len(x)),len(x)); L.setup(); note("crystal",L.slack(x))
        while time.time()-t0<sec:
            N=int(rng.choice([2,3,4,5,8])); lat=lats[rng.integers(len(lats))]; L=Cl(f,cell(lat,N),N); L.setup(); x=rng.random((N,dim))@L.A; note("random",L.slack(x))
            for w in (.25,.5,.8): note("cluster %.2f"%w,L.slack(rng.normal(size=(N,dim))*w))
            if N<=3 and time.time()-t0<.8*sec:
                q=minimize(lambda y:L.slack(y.reshape(N,dim)),(rng.normal(size=(N,dim))*.7).ravel(),method="L-BFGS-B",options=dict(maxiter=12,eps=1e-6)); note("minimised",q.fun)
        print("/".join(f.split("/")[-2:]),"smallest slack per electron:",{k:round(float(v),6) for k,v in lo.items()},flush=True)
main(float(sys.argv[1]))
