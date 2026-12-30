"""Check conventions, record counts, controls and replay coverage. Optional QMBL checkout argument."""
import csv,math,hashlib,json,sys
from pathlib import Path
def rows(name):
    with open(name) as f: return list(csv.DictReader(f))
def read(f):return [json.loads(x) for x in Path(f).read_text().splitlines()]
assert hashlib.sha256(Path("sources.npz").read_bytes()).hexdigest()=="78a06af93a028a5ea6c748d74fb8346d79c607829ee7347988b02034dc0832b0"
refs=rows("targets.csv")
out=rows("comparison.csv")
assert len(out)==len(refs)==65
hit=set()
for a,b in zip(refs,out):
    key=a["instance_id"]
    assert key==b["instance"]
    threshold=max(2*float(a["sigma"] or 0),1e-7)
    if len(sys.argv)>1:
        d=json.loads((Path(sys.argv[1])/"data"/(key+".json")).read_text())
        value=min((t for t in d["rows"] if t["bound_type"]=="variational" and not t.get("defect")),key=lambda t:t["energy"])
        factor=d["n_sites"]*(4 if d["model"]=="J1J2" else 1)
        assert abs(value["energy"]/factor-float(a["target"]))<1e-11
        assert abs((value.get("sigma") or 0)/factor-float(a["sigma"] or 0))<1e-11
    ok=float(b["estimate"])+threshold<float(a["target"])
    assert int(b["clears"])==ok and int(b["fresh"])==(ok and not a['prior'])
    if ok: hit.add(key)
assert len(hit)==18 and sum(int(a['fresh']) for a in out)==9
for name,part in [('replay','Hchain/'),('direct','Hchain/chain_30')]:
    verify=read(name+'.jsonl')
    assert {v['id'] for v in verify}=={h for h in hit if h.startswith(part)}
    for v in verify:
        assert abs(v["energy"]-float(next(b['estimate'] for b in out if b['instance']==v['id'])))<1e-8
    print(name,len(verify),max(abs(v['delta']) for v in verify))
assert all(float(r['difference'])>0 for r in rows("gas-priors.csv"))
assert all(abs(a['sourceEnergy']-{'pair':-.25,'dimer':-.375}[a['id']])<1e-10 for a in read('controls.jsonl'))
print('65 predictions, 18 above the gain threshold, 9 fresh, zero official')
