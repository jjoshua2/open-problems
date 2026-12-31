"""Referee program 4: names, hold-back cells, duplicates, registered and best values of floors*.csv against the registry copy and the benchmark's target list."""
import csv,json,re,sys
D="/home/user/open-problems/research/proved-bounds/dilute-gas/"
rows=[r for f in ("floors.csv","floors2d.csv") for r in csv.DictReader(open(D+f))]
names=[r["instance"] for r in rows]; print("rows",len(rows),"distinct",len(set(names)))
print("hold-back present:",[n for n in names if n in ("HEG3D/rect-3x3x2_36_P_18_18_5","HEG3D/bcc_27_P_27_0_2")], "in cells files:",[n for f in ("cells.csv","cells2d.csv") for n in open(D+f).read().split() if "36_P_18_18_5," in n or "27_P_27_0_2," in n])
reg={}
for r in csv.DictReader(open("/tmp/ri2/BEST_CERTIFIED_LOWER_BOUNDS.csv")):
    k=list(r); reg[r[k[0]]]=(float(r[k[3]]),r[k[6]])
print("registry columns",k[:7],"HEG rows",sum(x.startswith("HEG") for x in reg))
for r in rows:
    g=reg.get(r["instance"]); mine=float(r["registered"]) if r["registered"] else None
    if (g is None)!=(mine is None) or (g and abs(g[0]-mine)>1e-6): print("  registered differs",r["instance"],mine,g)
    if g and float(r["floor"])<=g[0]: print("  NOT BETTER than registry",r["instance"],r["floor"],g)
txt=open("/home/user/open-problems/targets/v1.json").read(); t=json.loads(txt); print("targets type",type(t).__name__,list(t)[:5] if isinstance(t,dict) else t[0])
def walk(o):
    if isinstance(o,dict):
        for k_ in ("id","instance","key","name"):
            if isinstance(o.get(k_),str) and o[k_].startswith("HEG"): yield o[k_],o
        for v in o.values(): yield from walk(v)
    elif isinstance(o,list):
        for v in o: yield from walk(v)
T=dict(walk(t)); print("HEG targets",len(T)); print(json.dumps(next(iter(T.items())))[:700] if T else "")
json.dump(T,open("/tmp/refqmb/T.json","w"))
miss=[n for n in names if n not in T]; print("not in target list",len(miss),miss[:8])
