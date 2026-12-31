import sys,numpy as np
z=np.load(sys.argv[1]); f,h,e,ch=z["f"],z["fh"],z["e"],z["ch"]; L=int(z["L"]); o,h1,x,hx=f[:,-2],h[:,-2],f[:,-1],h[:,-1]; Ep=np.median(x/o); x=x-Ep*o; hx=hx-Ep*h1; E=e.mean()
print("n",len(e),"E",E/L,"std e",e.std())
for lam in (0,.02,.04,.06):
    # psi2/psi1 = 1 + c x with constant normalised by one
    a=1-lam*x; b=e-lam*hx; r=a*(b-E*a); w=a*a; d=r.sum()/w.sum()/L; res=(r-d*L*w)/w.mean(); s=res.std()/len(e)**.5/L; top=np.sort(abs(res))[::-1][:6]; k=np.argsort(-abs(res))[:6]
    print(lam,"change %.5f +- %.5f"%(d,s),"top",top.round(0),"weights",w[k].round(2),"x",x[k].round(1))
