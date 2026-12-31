"""Both sides of the certificates' identity in exact interacting ground states of real cells (few electrons), with ../../fermions/breaker/ed_test.py (read again; it
applies c and c' to Fock states and takes nothing from the author but Z, the multipliers and the operator lists). usage: python3 correlated.py WORKDIR CASE NAME ..."""
import sys, os, json, pickle
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../fermions/breaker"))
from ed_test import run
from common import product
W, case, names = sys.argv[1], sys.argv[2], sys.argv[3:]
const = json.load(open(f"{W}/identity.json")); D = []
for n in names:
    d = pickle.load(open(f"{W}/{n}.pkl", "rb")); d["name"] = n; d["const"] = const[n]["constant"]; d["X"] = [product(x) for x in d["X"]]; D.append(d)
# cell, antiperiodic, electrons up and down, t', U of the state (not those of the certificates, so [H, X] does not vanish), certificates
if case == "a": run(5, 5, False, 1, 1, -0.3, 4.0, D)
if case == "b": run(5, 5, True, 2, 1, 0.25, 12.0, D)
if case == "c": run(5, 6, True, 1, 1, -0.5, 12.0, D)
if case == "d": run(6, 6, False, 1, 1, -0.2, 8.0, D)
