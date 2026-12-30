"""Rebuild the screen table from durable outputs without rerunning any Markov chain."""
import csv,hashlib,json,math,sys
from pathlib import Path
def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
parents=read("parents.json")
locked=read("locked.json")
summary=[]
def fmt(xs):
    n=len(xs)
    return "%+.3f ± %.3f"%(sum(x["gain"] for x in xs)*1.e6/n,
          math.sqrt(sum(x["se"]**2 for x in xs))*1.e6/n)
rows=list(csv.DictReader(open("comparison.csv")))
count=0
for pr,m in parents.items():
    fp=f"data/{pr}.json"
    assert digest(fp)==locked[pr]
    z=read(fp)
    assert z["diag"]["max_overlap"]<1.e-7
    support=read(f"results/{pr}-diagnostics.json")
    assert z["control"]["old_error"]<2e-8 and z["control"]["parent_z"]<4
    assert support["dev"]["sha256"]==z["control"]["sample_sha256"]
    a=[]
    seen={support["dev"]["sha256"]}
    for phase in ["fresh","confirm"]+(["longburn"] if pr=="421" else []):
        v=read(f"results/{pr}-{phase}.json")
        c=v["control"]
        assert v["locked_sha256"]==locked[pr] and c["phase"]==phase and c["pr"]==pr
        assert c["sample_sha256"] not in seen and support[phase]["sha256"]==c["sample_sha256"]
        seen.add(c["sample_sha256"])
        assert c["seed"]=={"fresh":590000,"confirm":690000,"longburn":790000}[phase]+int(pr)
        assert c["parent_z"]<4 and c["feature_error"]<2e-6 and c["matrix_error"]<1e-10 and c["hop_error"]<1e-6
        assert v["arms"]["parent"]["gain"]==0
        assert set(v["arms"])=={"parent",*z["arms"]}
        for key,x in {**v["arms"],**v["incremental"]}.items():
            k,_,r=key.partition("-");r=r or "parent"
            assert math.isclose(v["arms"][r]["energy"]-v["arms"][k]["energy"],x["gain"],abs_tol=1e-12)
            row,=[t for t in rows if t["original_pr"]==pr and t["stage"]==phase and t["proposal"]==k and t["reference"]==r]
            assert float(row["gain"])==x["gain"] and float(row["chain_se"])==x["se"]
            assert x["pass_gate"]==(x["clean"] and x["gain"]>max(1e-7,3*x["se"]))
            count+=1
        assert v["arms"]["selected"]["clean"] and support[phase]["support"]["selected"]["overlap"]>.9999
        a.append(v)
    assert sum(x["control"]["rows"] for x in a)<=24576
    wins=[x["arms"]["selected"]["pass_gate"] for x in a]
    assert wins=={"340":[True,True],"602":[True,True],"421":[False,True,True]}.get(pr,[False,False])
    summary.append([m["id"],pr,z["chosen"]["selected"]["method"],*[fmt([v["arms"][k] for v in a])
                    for k in ("selected","pair","triple")],fmt([v["incremental"]["joint-pair"] for v in a]),
                    sum(wins),len(a)])
    print(summary[-1])
assert count==len(rows)==264
for f,h in read("release.json")["sha256"].items():
    assert digest(f)==h,f
print("Checked",count,"comparisons and every release digest")
