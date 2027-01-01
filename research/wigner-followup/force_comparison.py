"""Evaluate the force tradeoff using both sides of exact brackets, no double-counted kinetic term."""
from fractions import Fraction as Q
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0,str(Path("../wigner-gaussian").resolve()))
from floors import atan_inv, sqrt_bounds, free_sum

assert __debug__
A, H = Q(11,50), 36*Q(39,640)
a,b = atan_inv(5)
c,d = atan_inv(239)
p,q = 16*a-4*d,16*b-4*c
pl,ph = sqrt_bounds(p)[0],sqrt_bounds(q)[1]
tl,th = sqrt_bounds(3)
wl,wh = map(Q,json.loads(Path("../certified-Wigner-corrected-scalar-calibration/CROSSCOMPARE.json")
                          .read_bytes())["intervals"]["w"]["intersection"])
meta = json.loads(Path("../certified-heg2d-smear/metadata.json").read_bytes())
rows = {row["instance"]:Q(row["physical_lower_exact"]) for row in csv.DictReader(open("finite/baseline.csv"))}
assert set(rows)=={x["instance_id"] for x in meta["instances"]} and len(rows)==73
out = []
for item in meta["instances"]:
    n = item["n_sites"]
    tri = item["lattice"]=="triangular"
    assert n>=16 and n>18/tl # d² >= N > 9 a²
    par = item["params"]
    r = Q(str(par["rs"]))
    S = Q(sum(free_sum(par[x],tri) for x in ("N_up","N_dn")),n*n)
    kl = 2*p*S*(4*p/th if tri else 2*p)
    kh = 2*q*S*(4*q/tl if tri else 2*q)
    assert kl/(2*ph*r)>A/43
    dl = (A/(sqrt_bounds(kh/H+43*A)[1]+sqrt_bounds(kh/H)[1]))**2
    dh = (A/(sqrt_bounds(kl/H+43*A)[0]+sqrt_bounds(kl/H)[0]))**2
    assert 0<dl<=dh and wh+dh<0
    x = (wl+dl)/(pl*r)+kl/(2*q*r*r)
    y = (wh+dh)/(ph*r)+kh/(2*p*r*r)
    name = item["instance_id"]
    assert x<=y<rows[name]
    out.append((rows[name]-y,name,(x*10**14).__floor__(),(y*10**14).__ceil__()))
with open("force_comparison.csv","w") as f:
    w=csv.writer(f,lineterminator="\n")
    w.writerow(["instance","lower_1e-14","upper_1e-14","prior_Ha_per_e"])
    for _,name,x,y in sorted(out):
        w.writerow([name,x,y,rows[name]])
gap,key,*_ = min(out)
print("Force tradeoff + free shells, wins 0 of 73. Closest",key,"gap at least",int(gap*10**9)/1000,"microHa/e")
