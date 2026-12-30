"""Rebuild the comparison table from Actions results and check the preserved directions."""
from pathlib import Path
import csv, json, hashlib, io, math, sys
root=Path(__file__).resolve().parent
read=lambda file:json.loads((root/file).read_text())
parents=read("parents.json")
checks=read("crosschecks.json")
measurements=read("measurements.json")
logs=read("progress.json")
assert set(checks)==set(parents) and len(parents)==5
for pr,c in checks.items():
    assert c["qualified"] and c["error"]<1e-9
    for name,h in c["files"].items():
        data=(root/name).read_bytes()
        assert len(data)==h["size"] and hashlib.sha256(data).hexdigest()==h["sha256"]
assert any("passed 4x4" in s for s in logs["sample-lattice"])
assert any(checks["299"]["connectedHash"] in s for s in logs["fresh-299"])
buf=io.StringIO()
w=csv.writer(buf,lineterminator="\n")
w.writerow("PR instance series arm holdout parent parent_se trial gain_micro paired_se_micro benefit_z best best_se parent_z peak_share norm_ess norm_ratio warnings pass_screen".split())
passed=[]
for series,items in measurements.items():
    expected={"fresh":{"299"},"repeat":{"299","602"}}.get(series,set(parents))
    assert set(items)==expected
    for pr,r in sorted(items.items()):
        p=parents[pr]
        independent=series in ("fresh","repeat")
        if independent:
            assert r["nfit"]==0 and r["ntest"]==6144
            assert r["sha256"]!=measurements["projection"][pr]["sha256"]
            key="fresh-299" if pr=="299" else "repeat-602"
        else:
            assert r["nfit"]*2==r["ntest"]
            assert r["sha256"]==measurements["projection"][pr]["sha256"]
            key="sample-"+pr
        assert any(r["sha256"]+"  sample.npz" in line for line in logs[key])
        z=abs(r["parent"]-p["bar"])/math.hypot(p["se"],r["chain_se"])
        assert z<=4 and r.get("bare_error",0)<1e-10
        for name,a in r["arms"].items():
            flags=[]
            assert abs(r["parent"]-a["energy"]-a["gain"])<1e-12
            if r.get("sea_z",10)<5:flags.append("sea")
            if r.get("norm_ess",201)<200:flags.append("ess")
            if r.get("norm_max_share",0)>.05:flags.append("norm_tail")
            if not .5<=a.get("norm_ratio",1)<=2:flags.append("norm_ratio")
            if a["peak_share"]>.05:flags.append("leverage")
            ok=not flags and a["gain"]>max(1e-7,3*a["se"])
            if ok:passed.append([series,pr,name])
            w.writerow([pr,p["id"],series,name,r["ntest"],r["parent"],r["chain_se"],a["energy"],round(a["gain"]*1e6,6),
                        round(a["se"]*1e6,6),round(a["gain"]/a["se"],4),p["bar"],p["se"],round(z,5),
                        round(a["peak_share"],6),r.get("norm_ess",""),a.get("norm_ratio",""),"|".join(flags),int(ok)])
if "--emit" in sys.argv:
    print(buf.getvalue(),end="")
else:
    assert (root/"comparison.csv").read_text()==buf.getvalue()
print("Passing screens",passed,file=sys.stderr)
