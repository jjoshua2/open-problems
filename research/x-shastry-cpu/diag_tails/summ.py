import numpy as np, glob
def hill(x,k):
    y=np.sort(np.abs(x-np.median(x)))[::-1]; return 1/np.mean(np.log(y[:k]/y[k]))
for f in sorted(glob.glob("poly_*.npz")+glob.glob("mix_*.npz")):
    d=np.load(f); e=d["e"]; o=d["o"][...,4]/144
    se=o.mean(1).std(ddof=1)/np.sqrt(o.shape[0])
    k=int(np.sqrt(len(e)))
    print(f, "n", len(e), "E %.6f (%.6f)"%(e.mean(), se), "hill %.2f"%hill(e,k), "max %.4f min %.4f"%(e.max(), e.min()))
