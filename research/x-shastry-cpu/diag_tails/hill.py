import sys, numpy as np
d = np.load(sys.argv[1]); e = d["e"]; T = d["T"]; lF = d["lF"]; N = 144
def hill(x, k):
    y = np.sort(np.abs(x - np.median(x)))[::-1]; return 1/np.mean(np.log(y[:k]/y[k]))
for k in (int(np.sqrt(len(e))), len(e)//100, len(e)//50):
    print("k", k, "hill", round(hill(e, k), 3))
m = np.median(e)
for q in (0.99, 0.995, 0.999):
    thr = np.quantile(np.abs(e-m), q); sel = np.abs(e-m) >= thr
    print("top", round(1-q,4), "count", sel.sum(), "E/N range", np.round([e[sel].min()/N, e[sel].max()/N],4), "frac above median", np.mean(e[sel] > m).round(3),
      "median R", np.median(T[sel,1]).round(1), "median |hostEL|/N", np.median(np.abs(T[sel,0])/N).round(3), "median logF", np.median(lF[sel]).round(2), "near-node frac R>1e4", np.mean(T[sel,1] > 1e4).round(3))
print("overall median R", np.median(T[:,1]).round(2), "frac R>1e4", np.mean(T[:,1]>1e4).round(5))
# contribution to variance
dev = (e-e.mean())**2; o = np.argsort(dev)[::-1]
print("variance share top 0.1%:", dev[o[:max(1,len(e)//1000)]].sum()/dev.sum(), " top 1%:", dev[o[:len(e)//100]].sum()/dev.sum())
