"""Cell-specific exploratory test of closed density-wave triads, 21 polarized electrons."""
from itertools import product
import sys
import json
from pathlib import Path
import numpy as np
from modes import setup, modes

n,d,r,L = setup(39)
def orbits():
    # All signs, rotations and reflections, each unordered triple just once.
    groups = {}
    vectors = [v for v in product(range(-6,7),repeat=2) if 13<=sum(i*i for i in v)<=37]
    for v in vectors:
        for w in vectors:
            h = tuple(-a-b for a,b in zip(v,w))
            if v < w < h and h in vectors:
                k = tuple(sorted(sum(i*i for i in q) for q in (v,w,h)))
                area = abs(v[0]*w[1]-v[1]*w[0])
                if 18<=area<=24:
                    groups.setdefault((area, k),[]).append([v,w,h])
    return groups

def triads(x):
    # Compare the near-hexagonal 20-site and least-strained 21-site triples.
    groups = orbits()
    ks = [(20,(20,25,25)), (21,(18,29,29))]
    p = x.reshape(len(x),n,d)
    cols = []
    for k in ks:
        q = np.stack(groups[k])
        phase = (p @ q.reshape(-1,d).T)*(2*np.pi/L)
        rho = np.exp(1j*phase).sum(1).reshape(len(x),-1,3)
        triple = rho.prod(2).real
        # Remove all equal-particle contractions. Keep the raw statistic too.
        conn = triple - np.sum(np.abs(rho)**2,axis=2) + 2*n
        cols.extend([triple.mean(1),conn.mean(1)])
    return np.stack(cols,axis=1)/n**1.5

def analyze(seed):
    z = np.load(f"39/{seed}.npz")
    E = z['e']
    x = z['x'].reshape(E.size,-1)
    p = json.loads(Path('39-frozen.json').read_text())['candidates']['primary']
    stats = []
    for start in range(0,len(x),128):
        y = x[start:start+128]
        names,f,_,_ = modes(39,y,selected=p)
        stats.append(np.column_stack([triads(y),f,f @ [p[t] for t in names]]))
    X = np.vstack(stats)
    u = X[:,-1]
    w = np.exp(2*(u-u.max()))
    w /= w.mean()
    def slope(f):
        a = f-f.mean()
        a /= a.std()
        v = 2*(a.reshape(E.shape)*(E-E.mean())).mean(1)*1e6/n
        return dict(gradient=float(v.mean()), se=float(v.std(ddof=1)/np.sqrt(len(v))))
    out = {}
    for i,key in enumerate(['20_raw','20_distinct','21_raw','21_distinct']+names):
        a = X[:,i]
        s = dict(base=float(a.mean()),shift=float((a*(w-1)).mean()),**slope(a))
        if i<4:
            F = X[:,4:-1]
            F = F-F.mean(0)
            s['after_removing_six_powers'] = slope(a - F @ np.linalg.lstsq(F,a-a.mean(),rcond=None)[0])
        out[key] = s
    Path(f"{seed}-triangles.json").write_text(json.dumps(out,indent=2)+"\n")
    print(seed, {k:(round(v["gradient"],2),round(v["se"],2),round(v["shift"],4)) for k,v in out.items()})
    print("partial", {k:[round(t,2) for t in v["after_removing_six_powers"].values()] for k,v in list(out.items())[:4]})
if __name__ == "__main__":
    for seed in sys.argv[1:]:
        analyze(int(seed))
