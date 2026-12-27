import numpy as np, os, cells
exec(open("capscan.py").read().split("eval_base=F0")[0])
R=TT[...,1]; V=TT[...,2]-w; U=TT[...,0]-m
def make(qk=None, vk=None, poly_scale=1.0, exp_scale=1.0, lin=None):
    qq = q if qk is None else qk
    kk = k if vk is None else vk
    a=1/(1+(R/qq)**2+(V/kk)**2)
    sp=s/(1+1e-10*(R/q)**2)
    G=-t*U+sp*V
    ex=np.exp(np.minimum(300, exp_scale*a*G))
    P=1+(1-a)*poly_scale*(G+sp*U*U)
    F=ex*P
    if lin is not None:
        F=1+lin*(F-1)
    return F
evaluate("base", make())
for ps in (0.0, 0.25, 0.5, 0.75):
    evaluate(f"poly x{ps}", make(poly_scale=ps))
for es in (0.5, 0.75, 1.25):
    evaluate(f"exp x{es}", make(exp_scale=es))
for qq in (20, 40, 100, 200):
    evaluate(f"switch q={qq}", make(qk=qq))
for kk in (1, 2, 8, 20):
    evaluate(f"switch k={kk}", make(vk=kk))
for ps in (0.5,):
  for lam in (0.7, 0.85):
    evaluate(f"poly {ps} mix {lam}", make(poly_scale=ps, lin=lam))
