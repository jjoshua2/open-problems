"""How strongly the soft bond pattern prefers one momentum: lowest cost over the median cost."""
import sys, numpy as np, vmcgap, fam
for n in sys.argv[1:]:
    c,ext,nb=vmcgap.load(n); r,out,_=fam.measure(c,ext,nb,1000)
    for ch in 'ST':
        o=sorted((q for q in out if q[0]==ch),key=lambda q:q[2]); w=np.array([q[2] for q in o]); print(n,c.N,ch,'lowest',[(q[1],round(float(q[2]),3)) for q in o[:4]],f'median {np.median(w):.3f} lowest/median {w[0]/np.median(w):.2f}',flush=True)
