"""Exploratory only. Rayleigh bounds use different, integer checks."""
from saturation import sectors,low
for i,sig,B,ids,M,W,k,q in sectors():
    vals=[]
    for U in ([1,2,2.5,3,3.5,4,5,6,6.06,6.07] if i in [0,6] else [2,3]):
        w,c=low(M,W,k,U*2,2 if i in (0,6) else 1)
        vals.append((U,round(float(w[0]/2),6),round(float((c[:,0]**2*W)@k),5)))
    print(i,sig,*vals,flush=True)
