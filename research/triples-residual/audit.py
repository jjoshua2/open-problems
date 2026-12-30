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

# These files contain the original plan, logs, raw cards and summary as strings.
for path in sorted(Path("evidence").glob("*.json")):
    archive=read(path)
    plan=json.loads(archive["plan.json"])
    q=json.loads(archive["summary.json"])
    if not q["passed"]:
        print("Retained failed attempt",path,q)
        continue
    r=json.loads(archive["entry.json"])
    a,b=[json.loads(archive[k+".json"]) for k in ("first","second")]
    assert r["verified"] and r["claim_ready"] and r["new_record"]
    assert a["state_hash"]==b["state_hash"] and a["variant"]!=b["variant"]
    assert json.loads(archive["logpsi.log"])["pass"]
    assert [a["seed"],b["seed"]]==plan["seeds"]
    assert a["seed"]!=b["seed"] and q["agreement_sigmas"]<=2.5
    assert not q.get("unreliable_sigma_seeds") and not q.get("burn_cap_seeds")
    pr=path.name.split("-")[0];m=parents[pr]
    assert q["mode"]!="accelerated" and r["instance_id"]==m["id"]
    assert r["energy_per_site"]==q["energy_per_site"] and r["sigma_per_site"]==q["sigma_per_site"]
    assert r["target"]["energy_per_site"]-r["energy_per_site"]>2*math.hypot(r["target"]["sigma_per_site"],r["sigma_per_site"])
    if pr=="421":root="entry"
    elif "upstream" in path.name:root="release/"+pr
    else:root="entries/"+pr
    params=digest(root+"/params.npz") if not root.startswith("entries/") else m["sha"]
    assert " ".join(["ENTRY",pr,digest(root+"/state.py"),params,locked[pr]]) in archive["package.log"]
    for c in (a,b):
        assert c["qualified"] and c["n_samples"]>=65536 and c["n_burn"]>0
        assert c["instance_id"]==m["id"] and c["status"] in ["pass","warn"]
        assert all(g["status"] in ["pass","warn"] for g in c["gates"])
        if pr=="421":
            assert c["full_budget"] and c["n_burn"]==256 and c["n_samples"]==131072
            assert c["kernel_checks"] and all(g["pass"] for g in c["kernel_checks"]) and c["repeat_check"]["pass"]
        else:
            assert all(g.get("pass") or g.get("status") in ["pass","warn"] for g in c["physics_gates"])
    print(path, q["mode"], q["energy_per_site"], q["warnings"])
for pr in parents:
    for phase,o in read(f"results/{pr}-omissions.json").items():
        v=read(f"results/{pr}-{phase}.json")
        assert abs(o["gain"]-v["arms"]["selected"]["gain"])<1e-12
        assert o["chain_flips"]==o["point_flips"]==int(pr=="299" and phase=="fresh")
        if pr!="421":
            worst=read(f"results/{pr}-position.json")[phase]
            assert worst["ix"]==o["point_index"]
            assert all(x["sign"] and x["grad_err"]<1e-7 and abs(x["energy"]-worst["energy"])<1e-5 for x in worst["checks"])
print("Deletion checks agree")

plans=read("submissions.json")
assert set(plans)=={"340","421","602"}
for pr,x in plans.items():
    assert x["instance"]==parents[pr]["id"] and x["sha"] and x["branch"] in x["url"]
    tag="research" if pr=="421" else "upstream"
    report=read(f"evidence/{pr}-{tag}.json")
    entry=json.loads(report["entry.json"])
    assert entry["target"]["energy_per_site"]==x["target"] and entry["target"]["sigma_per_site"]==x["target_se"]
    assert entry["instance_id"]==x["instance"] and entry["new_record"] and entry["claim_ready"]
    assert read("runs.json")["pre"+pr]["run"]==x["validation"]
print("Both gas packages and the Hubbard package have paired evidence and checked form links")
