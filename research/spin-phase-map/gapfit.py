"""Gap from the ground state alone: g = w - s^2/(W - w), exact if the pattern reaches one level plus weight at one higher energy W.
W is set by the family-independent rule W = c * z_J (z_J = sum of couplings at a site / 2 ... local exchange field); c fitted on training families only."""
import json,glob,numpy as np
R=[json.load(open(f)) for f in glob.glob('out/*.json')]; rows=[]
for r in R:
    for ch in 'TS':
        q=r.get(ch)
        if not q or q['omega']<1e-3 or q['Z']<.3: continue
        J=np.array([b[2] for b in r['bonds']]); rows.append((r['family'],r['N'],r['param'],ch,q['omega'],q['sigma'],q['gap'],2*np.abs(J).sum()/r['N'],-r['e']))
F=np.array([a[0] for a in rows]); C=np.array([a[3] for a in rows]); w,s,g,z,e=np.array([a[4:] for a in rows]).T; N=np.array([a[1] for a in rows])
train=np.isin(F,['chain','ladder','dimchain','square'])
for ch in 'TS':
    for nm,sc in (('J',np.ones_like(z)),('sumJ',z),('|e|',e),('omega',w)):
        m=(C==ch); best=min((np.sqrt(np.mean((w-s*s/(c*sc)-g)[m&train]**2)),c) for c in np.linspace(.3,15,400)); c=best[1]; p=w-s*s/(c*sc); t=m&~train
        print(ch,f'W-w = c*{nm:5s} c={c:.2f} train rms {best[0]:.3f}  test n={t.sum()} rms {np.sqrt(np.mean((p-g)[t]**2)):.3f}  plain bound rms {np.sqrt(np.mean((w-g)[t]**2)):.3f} bias {np.mean((p-g)[t]):+.3f} corr {np.corrcoef(p[t],g[t])[0,1]:.3f} vs {np.corrcoef(w[t],g[t])[0,1]:.3f}')
