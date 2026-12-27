"""run.py cell N irrep U tag seed set...   each set: base name; results appended to res/*.jsonl, finished sets are skipped"""
import sys, json, os, time, numpy as np; from model import *
name, N, ir, U, seed = sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), int(sys.argv[5]); sets = sys.argv[6:]
NS = int(os.environ.get("NS", 3)); NP = int(os.environ.get("NP", 2)); os.makedirs("res", exist_ok=True); fn = f"res/{name}_{N}_{ir}_U{U:g}_v3"; done = {}
if os.path.exists(fn + ".jsonl"): done = {r["set"]: r for r in map(json.loads, open(fn + ".jsonl"))}
c = Cell(name, N, U, ir); print(fn, c.R, c.E0, flush=True)
def feats(tags):
    out, bf = [pair(c)], []
    for t in tags:
        if t == "DH": out.append(dh(c))
        elif t == "BF1": bf.append(1)
        elif t == "BF2": bf.append(2)
        elif t == "HEG": out.append(triple(c, "E", fam=["q:qq"]))          # the electron-gas term: electron centre, electron neighbours
        elif t == "HSS": out.append(triple(c, "E", fam=["p:ss", "q:ss"]))  # empty/doubly occupied centre, spins around it
        elif t[0] in "EMQ": s1, s2 = (int(t[1]), int(t[2])) if len(t) > 2 else (1, 1); out.append(triple(c, t[0], s1, s2))
        else: raise ValueError(t)
    return out, bf
for st in sets:
    if st in done and not os.environ.get("REDO"): continue
    tags = [t for t in st.split("+") if t != "J"]; f, bf = feats(tags); m = Model(c, f, bf=bf); t0 = time.time()
    # starts: every finished set that shares the base (subset or superset), best ones first, plus fresh starts
    S = set(st.split("+")); cand = sorted([r for k, r in done.items() if set(k.split("+")) < S], key=lambda r: r["E"])[:NP]; cand += sorted([r for k, r in done.items() if set(k.split("+")) > S], key=lambda r: r["E"])[:1]
    st0 = [(r["set"], np.array([dict(zip(r["names"], r["th"])).get(n, 0.) for n in m.names])) for r in cand]; nf = NS if not cand or S <= {'J', 'BF1', 'DH'} else 0; st0 += [(f"fresh{z}", m.start(z, 25)) for z in range(nf)]; import glob; st0 += [('guide', np.array([dict(zip(Model(c, [pair(c)]).names, np.load(g))).get(n, 0.) for n in m.names])) for g in glob.glob(f'guide_{name}_{N}_{ir}_*.npy') if S == {'J'}]; st0 = [x for x in st0 if x[0] != 'fresh0' or not any(y[0] == 'guide' for y in st0)]; best = None; al = []
    for src0, t_ in st0:
        t_, E_ = m.opt(t_, tol=1e-6 * c.L / 16, log=lambda *a: print("   ", st, src0, a[0], "%.7f" % a[1], "%.1e" % a[2], a[3][1], flush=True) if a[0] % 3 == 2 else None); al.append((src0, round(float(E_), 6), m.it))
        if best is None or E_ < best[0]: best = (E_, t_, src0, m.it, m.gn)
    E, th, src, m.it, m.gn = best
    v = m.wf(th); var = np.linalg.norm(c.mul(v)) ** 2 - E * E; r = dict(set=st, E=E, E0=c.E0, var=var, ov=float((v @ c.v0) ** 2), n=m.n, it=m.it, gn=float(m.gn), start=src, starts=al, sec=time.time() - t0, names=m.names, th=list(map(float, th))); done[st] = r; open(fn + ".jsonl", "a").write(json.dumps(r) + "\n")
    print("%-22s n %3d  E %.6f  err %.5f (%.2f%%)  var %.4f  ov %.5f  it %d %.0fs from %s | %s" % (st, m.n, E, E - c.E0, 100 * (E - c.E0) / abs(c.E0), var, r["ov"], m.it, r["sec"], src, " ".join("%.5f" % x[1] for x in al)), flush=True)
