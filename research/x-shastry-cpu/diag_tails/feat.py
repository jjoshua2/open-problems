import numpy as np, second
d=np.load("table_direct07.npz"); TT=d["TT"].astype(float); X=d["X"]; e=d["e"]; tw=d["tw"]; N=144
l,g=second.logF(TT,*tw)
F=np.exp(l[:,-1])*g[:,-1]
h=TT[:,:-1,3]; fl=h!=0
lr=l[:,:-1]-l[:,-1:]
ratio=np.where(fl, np.exp(np.clip(lr,-50,50))*g[:,:-1]*g[:,-1:], 0)
m=np.median(e); dev=np.abs(e-m)
k=int(np.sqrt(len(e)))
top=np.argsort(dev)[::-1][:k]
rest=np.argsort(dev)[:len(e)//2]
def summ(name, v):
    print(f"{name:28s} tail median {np.median(v[top]): .3f}  bulk median {np.median(v[rest]): .3f}  tail q10 {np.quantile(v[top],.1): .3f} tail q90 {np.quantile(v[top],.9): .3f}")
summ("log|F|", l[:,-1])
summ("median neighbor log|F|", np.median(np.where(fl, l[:,:-1], np.nan), axis=1))
summ("log|F| - median nb", l[:,-1]-np.nanmedian(np.where(fl, l[:,:-1], np.nan), axis=1))
summ("median Psi ratio", np.median(np.where(fl, ratio, np.nan), axis=1))
summ("host EL/N", TT[:,-1,0]/N)
summ("R", TT[:,-1,1])
summ("W/N", TT[:,-1,2]/N)
summ("sign F", np.sign(F))
# fraction of tail with log|F| - median nb log|F| > 1
diff=l[:,-1]-np.nanmedian(np.where(fl, l[:,:-1], np.nan), axis=1)
print("tail frac local max diff>1", np.mean(diff[top]>1).round(3), "bulk", np.mean(diff[rest]>1).round(3))
print("tail frac local max diff>0.5", np.mean(diff[top]>0.5).round(3), "bulk", np.mean(diff[rest]>0.5).round(3))
print("tail high E frac", np.mean(e[top]>m).round(3))
