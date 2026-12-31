"""Referee program 9: location and size of the smallest relative margins (D-P)/D and (Kb-|K|)/Kb, refined in 40 digits around every low local minimum of a 1e-4 grid (3 levels, final step 1e-8).  Not part of the strict check."""
import sys,glob,re,json
import numpy as np, mpmath as mp
sys.path.insert(0,"/home/user/open-problems/research/proved-bounds/dilute-gas/breaker")
import ref_radial as R
D="/home/user/open-problems/research/proved-bounds/dilute-gas/"; out={}
for f in sorted(glob.glob(D+"certs*/rs*.json"),key=lambda s:("2d" in s,float(re.search(r"rs([\d.]+)\.json",s)[1]))):
    c=R.load(f); dim=2 if "l" in c else 3; h=mp.mpf(dim)/2; pi=mp.pi; n=3/(4*pi) if dim==3 else 1/pi; a,b,p,o,eps,tau,pw,eta,mu=(c[k] for k in ("a","b","p","o","eps","tau","pw","eta","mu"))
    DC,DX=R.merge(*R.prod(p,a,p,a)); KC,KX=R.merge(*R.prod(o,b,o,b)); KC=[k*(x/pi)**h for k,x in zip(KC,KX)]
    if dim==3: LC,LX=R.prod(p,a,o,b); LC=[mp.sqrt(4*pi)*l*(x/pi)**h for l,x in zip(LC,LX)]; C1=eps*n*mp.sqrt(4*pi)*mp.fsum(o); S=[(l,0,x) for l,x in zip(LC,LX)]
    else: S=[(x*4*y*y/pi,1,y) for x,y in zip(c["l"],c["c"])]+[(x*y/pi,0,y) for x,y in zip(c["t"],c["d"])]; C1=2*eps*n*mp.fsum(c["t"])
    def make(lib):
        E,ERF,SQ,cv=(mp.exp,mp.erfc,mp.sqrt,lambda x:x) if lib=="mp" else (np.exp,R.erfc,np.sqrt,float); sm=mp.fsum if lib=="mp" else sum; mx=(lambda x:max(x,0)) if lib=="mp" else (lambda x:np.maximum(x,0)); ab=abs
        dc=[(cv(x),cv(y)) for x,y in zip(DC,DX)]; kc=[(cv(x),cv(y)) for x,y in zip(KC,KX)]; s=[(cv(x),k,cv(y)) for x,k,y in S]; e_,t_,p_,et,m_,c1=map(cv,(eps,tau,pw,eta,mu,C1))
        def F(r):
            Dv=sm(x*ERF(y**.5*r if lib!="mp" else SQ(y)*r) for x,y in dc)/r; u=(r/t_)**p_; e1=(1-et)*E(-u); e2=et*E(-m_*r*r); kb=e1+e2; g=1/SQ(1+kb); L=sm(x*(1-k*y*r*r)*E(-y*r*r) for x,k,y in s)
            lap=e1/r**2*(p_*u*(p_*u-p_-1) if dim==3 else p_*p_*u*(u-1))+e2*(4*m_*m_*r*r-2*dim*m_); P=c1*(1-g)+e_*g*mx(L)+e_**2/4*mx(lap)/(1+kb); return (Dv-P)/Dv,(kb-ab(sm(x*E(-y*r*r) for x,y in kc)))/kb
        return F
    Fn,Fm=make("np"),make("mp"); r=np.linspace(.01,9.0,89901); V=Fn(r); res=[]
    for q in (0,1):
        v=V[q]; i=[k for k in range(1,len(r)-1) if v[k]<=v[k-1] and v[k]<v[k+1]]; i=sorted(i,key=lambda k:v[k])[:3]; best=(mp.mpf(9),0)
        for k in i:
            x=mp.mpf(float(r[k])); st=mp.mpf(10)**-5
            for _ in range(4): cand=[(Fm(x+m*st)[q],x+m*st) for m in range(-11,12)]; w,x=min(cand); st/=10
            best=min(best,(w,x))
        res+= [float(best[0]),float(best[1])]
    out[f.split("/")[-2]+"/"+f.split("/")[-1]]=res; print(f.split("/")[-2],f.split("/")[-1],"min (D-P)/D %.3e at r=%.6f   min (Kb-|K|)/Kb %.3e at r=%.6f"%tuple(res),flush=True)
json.dump(out,open("/tmp/refqmb/margins.json","w"))
