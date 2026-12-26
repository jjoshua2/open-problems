"""Convergence-controlled test of fixed-exponent variance extrapolation, tJ 6x6 4h.
Compares: original-ramp (underconverged) pairs vs converged pairs.
Also computes implied omegas and the eps1-bound consistency."""
import json, glob, numpy as np
P=1.18
def two(v,e,p): r=(v[1]/v[0])**p; return (e[1]-r*e[0])/(1-r)
def rd(pat):
    out={}
    for f in sorted(glob.glob(pat)):
        for l in open(f):
            if '"path"' in l:
                r=json.loads(l); out[r['path']]=(r['chi'],r['E'],r['var'])
    return out
orig=rd('r_6x6.log'); conv=rd('qconv.log')
print('=== original ramp (underconverged) vs converged states ===')
rows=[]
for k in sorted(conv):
    d=k.split('_')[-1].split('.')[0]  # multiplet chi label
    o=orig.get(f'/tmp/mv/s_6x6_{d}.h5')
    c=conv[k]
    print(f"chi{d:>4}: dense {c[0]:5d}  E {c[1]:.6f} (orig {o[1]:.6f}, dE {c[1]-o[1]:+.5f})  var {c[2]:.5f} (orig {o[2]:.5f}, dvar {100*(c[2]-o[2])/o[2]:+.1f}%)")
    rows.append((d,c,o))
print()
print('=== two-point extrapolations (committed E0 was -21.09697 from orig 815,1286 pair) ===')
cl=[conv[k] for k in sorted(conv)]
for a,b in zip(cl,cl[1:]):
    e0=two((a[2],b[2]),(a[1],b[1]),P)
    omb=b[2]/(b[1]-e0); oma=a[2]/(a[1]-e0)
    print(f"conv pair dense {a[0]},{b[0]}: E0(p1.18) {e0:.5f}  implied omega {oma:.2f},{omb:.2f}")
# and original pairs for contrast
ol=[orig[k] for k in sorted(orig)]
print()
for a,b in zip(ol,ol[1:]):
    e0=two((a[2],b[2]),(a[1],b[1]),P)
    omb=b[2]/(b[1]-e0)
    print(f"orig pair dense {a[0]},{b[0]}: E0(p1.18) {e0:.5f}  implied omega_hi {omb:.2f}")
