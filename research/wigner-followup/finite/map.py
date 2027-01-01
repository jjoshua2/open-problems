"""Compute exact HEG2D density hull after interval runs. Run in this directory."""
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
import csv
import json
import subprocess
import sys

sys.path.insert(0, str(Path("../../wigner-gaussian").resolve()))
from floors import atan_inv, sqrt_bounds, free_sum

if not __debug__:
    raise RuntimeError("Assertions required")
a,b = atan_inv(5)
c,d = atan_inv(239)
PL,PH = 16*a - 4*d, 16*b - 4*c
TH = sqrt_bounds(3)[1]


def down(x, n=12):
    return Q((x*10**n).__floor__(), 10**n)


@lru_cache(None)
def image(d, n, tri):
    x = down(min(Q(50), d*PL*n/(TH if tri else 1)))
    u = term = Q(1)
    for i in range(1,101):
        term *= x/i
        u += term
    y = -down(-1/u,18)
    assert 0 < y < 1
    return (1+2*y+2*y**4+2*y**9/(1-y))**2


def witness(f):
    data = subprocess.check_output([sys.executable, "make_input2d.py", str(f)])
    assert data == f.with_suffix(".in").read_bytes()
    log = f.with_suffix(".out").read_text().splitlines()
    assert log[-1] == "ALL RADII AND MOMENTA PASS"
    assert all(any(x.startswith(f"ALL MODE {i} PASS") for x in log) for i in range(3))
    lines = data.decode().splitlines()

    def unpack(line):
        u = list(map(int, line.split()))
        assert len(u)%2 == 0
        return [Q(i,j) for i,j in zip(u[::2],u[1::2])]

    a,b,c,d,p,o,l,t,scalars = map(unpack, lines[1:])
    assert [len(v) for v in (a,b,c,d)] == list(map(int,lines[0].split()))
    assert [len(v) for v in (a,b,c,d)] == [len(v) for v in (p,o,l,t)]
    assert sum(p)==1 and min(t)>=0 and len(scalars)==5
    eps = scalars[0]
    cl = Q(0)
    for x,y in zip(a,p):
        pi,side = (PL,1) if y>0 else (PH,0)
        cl -= y*(sqrt_bounds(x/pi)[side] + sqrt_bounds(1/(pi*x))[side])
    cl = down(cl,14)
    print(f.stem, "epsilon", eps, "classical", cl)
    return f.stem, eps, cl, d, t


@lru_cache(None)
def points(n,tri):
    ans = []
    for name,eps,cl,d,t in ws:
        upper = sum(w*x*image(x,n,tri) for x,w in zip(d,t))/PL
        C = cl+eps/2*(sum(t)/PH-upper)
        r = 1/eps**2
        ans.append((r,down(r*C),name))
    return ans


rows = list(csv.DictReader(Path("baseline.csv").open()))
smear = Path("../../certified-heg2d-smear")
ref = json.loads((smear/"registry.json").read_bytes())
meta = json.loads((smear/"metadata.json").read_bytes())
assert meta["commit"] == ref["metadata_commit"] == "8f93cdc52874c5da118c520485f6ce9b5d2eda16"
m = {x["instance_id"]:x for x in meta["instances"]}
old = {x["id"]:x for x in ref["certificates"]}
assert len(rows)==len(m)==73 and set(old)==set(m)=={x["instance"] for x in rows}
ws = [witness(f) for f in sorted(Path(".").glob("*.json"))]
groups = {}
info = {}
for row in rows:
    key = row["instance"]
    h = m[key]
    n = h["n_sites"]
    p = h["params"]
    tri = h["lattice"]=="triangular"
    assert h["lattice"] in ("triangular","square") and h["sha"]==old[key]["official_metadata_blob_sha"]
    assert p["twist"]=="Gamma" and h["boundary"]=="P" and n==p["N_up"]+p["N_dn"]
    k = sum(free_sum(p[s],tri) for s in ("N_up","N_dn"))
    assert k==old[key]["kinetic_integer_sum"]
    K = down(Q(k,n*n)*(4*PL/TH if tri else 2*PL))
    r = Q(str(p["rs"]))
    assert r==Q(old[key]["rs"])
    base = Q(row["physical_lower_exact"])
    assert n*base==Q(row["storage_total_lower_exact"]) and n==int(row["storage_per_physical_factor"])
    g = n,tri,p["N_up"],p["N_dn"]
    groups.setdefault(g,[]).append((r,base*r*r,key))
    info[key] = g,K,r,base


wins = []
with open("comparison.csv","w") as out:
    writer = csv.writer(out,lineterminator="\n")
    writer.writerow("instance prior candidate total gain left right status".split())
    for key,(g,K,r,base) in info.items():
        pts = [(Q(0),K,"free")] + groups[g] + points(*g[:2])
        # Require at least one new endpoint. Also show actual misses.
        v,s,t = max(((u*(b-r)+v*(r-a))/((b-a)*r*r),s,t)
                    for a,u,s in pts for b,v,t in pts if a<=r<=b and a<b
                    and (s.startswith(("fit","trial")) or t.startswith(("fit","trial")))
                    and s!=key and t!=key)
        val = down(v,9)
        writer.writerow([key,base,val,g[0]*val,val-base,s,t,"win" if val>base else "keep"])
        if val>base:
            wins.append((val-base,key))
print(len(wins), "wins of",len(info))
for gain,key in min(wins),max(wins):
    print(key,gain,float(gain))
