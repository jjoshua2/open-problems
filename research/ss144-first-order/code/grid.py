import os, sys, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pair, cells
here = os.path.dirname(os.path.abspath(__file__))
z = np.load(os.path.join(here, "..", "host.npz")); L, M, b, J = cells.cell(str(z["name"])); N = L*M; J = np.asarray(J, float)
d = np.load(os.path.join(here, "..", "runs", "pilot.npz")); O, RB = d["O"], d["RB"]
r, Eb, Rb = RB[..., 0], RB[..., 1], RB[..., 2]; act = r != 0
diag = np.where(act, -J/4, J/4).sum(1); hr = np.where(act, .5*J*r, 0)
m0, q0 = -54.85266736029199, 37.215403809691246
def F(E, R, t, m, q):
    u = E - m; a = 1/(1+(R/q)**2); return np.exp(-t*a*u)*(1-t*(1-a)*u)
F0 = F(O[:,0], O[:,1], .25, m0, q0)
def est(t, m, q, s):
    f = F(O[s,0], O[s,1], t, m, q); e = diag[s] + (hr[s]*F(Eb[s], Rb[s], t, m, q)).sum(1)/f
    w = (f/F0[s])**2; return (w*e).sum()/w.sum()/N, w.sum()**2/(w*w).sum()/len(w)
tr = np.arange(len(O)) < len(O)//2
res = []
for t in (.15,.2,.25,.3,.35,.4,.5):
  for dm in (-1,-.5,0,.5,1):
    for qs in (.25,.5,1,2,4,8):
      e, eff = est(t, m0+dm, q0*qs, tr)
      if eff > .5: res.append((e, t, dm, qs, eff))
res.sort()
for e,t,dm,qs,eff in res[:8]: print(f"{e:.6f} t {t} dm {dm} qs {qs} eff {eff:.2f} held {est(t,m0+dm,q0*qs,~tr)}")
e,t,dm,qs,eff = res[0]
json.dump(dict(t=t, m=m0+dm, q=q0*qs, train=e, held=est(t,m0+dm,q0*qs,~tr)[0]), open(os.path.join(here,"..","runs","fit_grid.json"),"w"), indent=1)
