# final energies from the long runs: python3 finals.py RS COEF DIR...
import sys, glob, numpy as np, eg
rs=float(sys.argv[1]); g=eg.load(rs); g.layer(1.5); z=np.load(sys.argv[2]); c=np.zeros(eg.NF); c[:len(z['c'])]=z['c']; iu=np.triu_indices(eg.NF); cc=np.outer(c,c); f=cc[iu]*np.where(iu[0]==iu[1],1,2); tot=[]
for D in sys.argv[3:]:
    E=[];K=[];lp=[]
    for q in sorted(glob.glob(D+'/b*.npz')):
        d=np.load(q); lap=d['l']@c; gg=d['G'].astype(float)@f; E.append(1e6/g.n*(d['V']-.5*(lap+gg))); K.append(1e6/g.n*np.stack([-.5*(lap+gg),.5*gg])); lp.append(d['lp'])
    E=np.concatenate(E); K=np.concatenate(K,1); lp=np.concatenate(lp); T,W=E.shape; stuck=((lp[4:]==lp[:-4]).any(0)).sum(); m=E.mean(0); k=E.mean(1)
    h=T//2; parts=np.concatenate([E[:h],E[h:2*h]],1); B=h*parts.mean(0).var(ddof=1); w=parts.var(0,ddof=1).mean(); rhat=np.sqrt((w*(h-1)/h+B/h)/w)
    a=E-E.mean(); rho=[(a[:-t]*a[t:]).mean()/(a*a).mean() for t in range(1,6)]; dk=(K[0]-K[1]).mean(0)
    print(f'{D}: {E.size} samples, E {E.mean():.2f} +- {m.std(ddof=1)/W**.5:.2f} (chains), {E.std()/E.size**.5:.2f} (independent); sd {E.std():.1f}; split R-hat {rhat:.4f}; autocorrelation {np.round(rho,3)}; halves {E[:h].mean():.2f} {E[h:].mean():.2f}; kinetic forms differ {dk.mean():.2f} +- {dk.std(ddof=1)/W**.5:.2f}; stuck {stuck}'); tot.append((E.mean(),m.std(ddof=1)/W**.5))
t=np.array(tot); w=1/t[:,1]**2; print('combined',round((w*t[:,0]).sum()/w.sum(),2),'+-',round(w.sum()**-.5,2))
