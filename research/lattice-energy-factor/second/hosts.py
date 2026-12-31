"""cells.json: for each cell the pair state it starts from, the six numbers of the second-order factor and the forecast made with them."""
import importlib.util, json, os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); import pair
_s = importlib.util.spec_from_file_location("first_opt", os.path.join(here, "..", "opt.py")); sys.modules.setdefault("pair", pair); first_opt = importlib.util.module_from_spec(_s); _s.loader.exec_module(first_opt)
CELLS = json.load(open(os.path.join(here, "cells.json"))) if os.path.exists(os.path.join(here, "cells.json")) else {}
def load(path):
    z = np.load(path); kind, ext = str(z["kind"]), tuple(int(v) for v in z["ext"]); N, b, *_ = first_opt.cluster(kind, ext); x = np.asarray(z["x"], np.int32); return pair.Cell(N, b, np.ones(len(b)), np.ascontiguousarray(z["f"], float)), x, f"{kind}_{N}"
def cell(name): r = CELLS[name]; return (*load(os.path.join(here, "..", "data", r["host"]))[:2], np.array([r["t"], r["m"], r["q"], r["s"], r["w"], .25, .5, r["k"]]), r)
