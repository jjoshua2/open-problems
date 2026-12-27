import numpy as np, cells
exec(open("capscan.py").read().split("eval_base=F0")[0])
# host ratios: Psi ratio = host ratio * Fnb/F. host ratio from h.
# Instead build states: host is F=1
evaluate("host", np.ones_like(F0))
# interpolate log factor: F^p already
# mixture amplitude: Psi = psi * (1-lam + lam*F) ? sign issues
for lam in (0.5, 0.7, 0.85, 0.95):
    evaluate(f"lin mix {lam}", (1-lam) + lam*F0)
# first order: exp(-tau (E-m)) with switch based on R
E=TT[...,0]; R=TT[...,1]
for tau in (0.02, 0.05, 0.1, 0.2):
    for qq in (q, 2*q, 0.5*q):
        a=1/(1+(R/qq)**2)
        Ff=np.exp(np.minimum(300, -tau*a*(E-m)))*(1-(1-a)*tau*(E-m))
        evaluate(f"first tau={tau} q={qq:.0f}", Ff)
