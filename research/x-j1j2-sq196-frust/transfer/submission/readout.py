from analyze import decide
import csv,json
with open("extend/baselines.csv") as f:
    prior={r["instance_id"]:r for r in csv.DictReader(f)}
d=decide(["out/long216-719191.npz","out/long216-719203.npz"],prior)
print(json.dumps(d,default=lambda x:x.item(),allow_nan=False,indent=2))
