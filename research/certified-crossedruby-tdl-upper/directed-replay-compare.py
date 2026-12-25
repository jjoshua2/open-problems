import certify_tensor as c,json,contextlib,io
from fractions import Fraction as F
e=json.load(open("exact_replay.json"));d={r["file"]:r for r in json.load(open("directed_replay.json"))}
for a in e:
 b=d[a["file"]]
 with contextlib.redirect_stdout(io.StringIO()):r=c.verify(a["file"],False)
 assert r==b and F(r["physical_lo"])<=F(a["physical_lo"])<=F(r["physical_hi"])
 print("DIRECTED EXACT MATCH",r["file"],r["upper"],float(F(r["physical_hi"])-F(r["physical_lo"])),flush=True)
