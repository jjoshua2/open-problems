"""Arithmetic sensitivity only; no remeasurement, chain deletion or score update."""
import json
import sys
from fractions import Fraction as F
from math import isqrt

d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "input.json"))
m, n, k = (d[x] for x in ("m", "n", "k"))
assert m*n == d["n_samples"] and 0 < k < m
assert F(d["high_chain_fraction"]) == F(k,m)
assert F(d["sigma_total"]) == F(d["sigma_chain_means_total"])
s = F(d["sigma_site"])
mu = F(d["mean_site"])
bound2 = s*s * (m-1)*k/(m-k)
# Round sqrt upward at 1e-12 in the same per-site convention as the card.
scale = 10**12
q = bound2 * scale**2
root = isqrt(q.numerator // q.denominator)
if root*root < q:
    root += 1
delta = F(root,scale)
assert delta*delta >= bound2 and (delta-F(1,scale))**2 < bound2
upper = mu+delta
print("reported-input delta upper:", float(delta))
print("reported-input upward mean upper:", float(upper))
for key in ("record_632","prior_internal_point"):
    margin=F(d[key])-upper
    assert margin > 0
    print(key,"remaining nominal point margin:",float(margin))
