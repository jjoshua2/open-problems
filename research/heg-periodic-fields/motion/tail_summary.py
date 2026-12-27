# SPDX-License-Identifier: Apache-2.0
"""Independent standard-library audit and reduction of the three tailpair JSONs."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, stdev

CELLS = {
    "refit64": (64, "mxG64r31Refit", "1a599e522898698cfe41018c15ab4cc71c45a9b010fa6de7478c87cb6a8b161c"),
    "refit128": (128, "mxG128r31Refit", "4757ca9290c9e2bf5af2a81e4d88b7d9ad1b3ae6b3be126814231dfea8d57644"),
    "flex128": (128, "mxGflex", "c60e6efc2fe122abed3408cec0ed17082be7c6d1c8287c344064925f8bb3f190"),
}
ARMS = ("direct", "guide")
FIELDS = "E B coreE tailE coreB tailB mass hardB hardMass T Zratio".split()
JOINT = [(arm,k) for k in ("E","B") for arm in (*ARMS,"partition")]
DIAG = ("E","B","hardMass")
KC = 1.5e6/31**2
REF = -30960.


def close(x, y, tol=2e-10):
    assert math.isclose(x, y, rel_tol=2e-11, abs_tol=tol), (x,y)


def verify_mix(out, rows, coeff, offset=0):
    """Signed linear combination of independent summaries, keeping common blocks."""
    assert len(rows)==len(coeff)>0
    def err(values):
        return math.hypot(*(w*v for w,v in zip(coeff,values)))
    for k in ("value","start","time"):
        pairs = [r[k] for r in rows]
        close(out[k][0], math.fsum(a*p[0] for a,p in zip(coeff,pairs))+(offset if k=="value" else 0))
        close(out[k][1], err(p[1] for p in pairs))
    if "blocks" in rows[0]:
        assert all(r["blocks"].keys()==out["blocks"].keys() for r in rows)
        close(out["lagSE"], err(r["lagSE"] for r in rows))
        for b,v in out["blocks"].items():
            close(v, err(r["blocks"][b] for r in rows))
        close(out["maxBlockSE"], max(out["blocks"].values()))


def identities(vals, level=1):
    close(vals["E"], level*REF + vals["coreE"]+vals["tailE"],1e-8)
    close(vals["B"], vals["coreB"]+vals["tailB"])
    close(vals["Zratio"], level+(vals["T"]-vals["B"])/KC)


def verify_job(j, expected, guide, seen):
    c, m, hits = j["cfg"],j["motion"],j["highCounts"]
    assert c==expected and len(hits)==len(m["chainIDs"])==len(m["chargeMoves"])==12
    seed,count,t,i = (c[k] for k in ("seed","count","tw","rep"))
    key = (f"guide{c['fit']}t1{t}s{i}" if guide else f"mobile{c['n']}r31b{i}t1{t}")
    assert j["key"]==f"paired{seed}b{c['burn']}{key}x{count}"
    for token in [seed, *m["chainIDs"]]:
        assert token not in seen, ("reused seed or path",token)
        seen.add(token)
    assert all(len(k)==32 and int(k,16)>=0 for k in m["chainIDs"])
    close(m["minFrequency"], min(m["chargeMoves"])/(count-1))
    assert .3<m["minFrequency"]<=1 and 0<=j["reversal"]<1e-6 and max(map(abs,j["error"]))<1e-5
    assert j["seconds"]>0 and 0<j["weight"]["ESS"]<=1+1e-12
    assert len(j["accept"])==2 and all(len(row)==12 and all(0<=v<=1 for v in row) for row in j["accept"])
    assert all(type(v) is int and 0<=v<=count for v in hits)
    values = j["values"]
    assert set(values)==set(FIELDS) and all(len(p)==2 and p[1]>=0 for p in values.values())
    identities({k:v[0] for k,v in values.items()})
    j["diagnostics"]["hardMass"] = j["tailDiagnostics"]
    for k in DIAG:
        d = j["diagnostics"][k]
        assert d["value"]==values[k] and d["tau"]==j["tau"][k]>=1
        close(d["lagSE"], math.sqrt(d["tau"]*d["influenceVariance"]/(12*count)))
        assert set(d["blocks"])=={str(b) for b in (8,32,128,512,1024,2048) if 2*b<=count}
    p = values["hardMass"][0]
    peak = j["qOverC"][-1]
    assert (peak>10)==(sum(hits)>0)
    if guide:
        norm = j["weight"]["mean"]
        close(1/norm,values["Zratio"][0])
        # For a hit, 1/(1+max(q/c)) <= w < 1/11.
        mass = 12*count*norm*p
        assert sum(hits)/(1+peak)-1e-10<=mass<=sum(hits)/11+1e-10
        return
    close(j["weight"]["mean"],1)
    h = [x/count for x in hits]
    close(p,mean(h))
    close(values["hardMass"][1],stdev(h)/math.sqrt(12))
    start = j["tailDiagnostics"]["start"]
    close(start[0],mean(h[::2])-mean(h[1::2]))
    close(start[1],math.hypot(stdev(h[::2]), stdev(h[1::2]))/math.sqrt(6))
    r = j["residence"]
    assert hits==r["counts"] and len(r["lengths"])==12
    for a,durations in enumerate(r["lengths"]):
        assert sum(durations)==hits[a] and all(0<v<=count for v in durations)
        assert len(durations)==r["entries"][a]+r["left"][a]==r["exits"][a]+r["right"][a]
        into, out = [sum(b[a] for b in j[k]) for k in ("proposalEntries","proposalExits")]
        assert into>=r["entries"][a] and out>=r["exits"][a] and r["right"][a]-into+out in (0,1)
    assert r["runs"]==sum(map(len,r["lengths"]))
    assert r["maxRun"]==max((v for a in r["lengths"] for v in a),default=0)


def verify_group(g, jobs):
    for arm in ARMS:
        rows = [j for j in jobs if j["arm"]==arm]
        for k in FIELDS:
            vals = [j["values"][k] for j in rows]
            close(g[arm][k]["value"][0],mean(p[0] for p in vals))
            close(g[arm][k]["value"][1],math.hypot(*(p[1] for p in vals))/len(vals))
            if k in DIAG:
                verify_mix(g[arm][k],[j["diagnostics"][k] for j in rows],[1/len(rows)]*len(rows))
        for mode in ("value","start","time"):
            identities({k:g[arm][k][mode][0] for k in FIELDS},int(mode=="value"))
    d,a,z,p = [g[k] for k in (*ARMS,"directMinusGuide","partition")]
    for k in FIELDS:
        verify_mix(z[k],[d[k],a[k]],[1,-1])
    for k in ("E","B"):
        verify_mix(p[k],[d["core"+k],a["tail"+k]],[1,1],REF if k=="E" else 0)
    C = g["jointCovariance"]
    for matrix,stats in ((C,[g[arm][k] for arm,k in JOINT]),(g["deltaCovariance"],[z[k] for k in FIELDS])):
        assert len(matrix)==len(stats)
        for i,row in enumerate(matrix):
            assert len(row)==len(stats)
            close(row[i],stats[i]["value"][1]**2,1e-17)
            for j,v in enumerate(row):
                close(v,matrix[j][i])
                assert abs(v)<=stats[i]["value"][1]*stats[j]["value"][1]+1e-9
    # The reused partition and either parent are correlated.
    for i,k in ((0,"E"),(3,"B")):
        for j,component in ((i,"tail"),(i+1,"core")):
            close(C[i+2][i+2]+C[j][j]-2*C[i+2][j], z[component+k]["value"][1]**2)


def rates(rows):
    hits = [h for j in rows for h in j["highCounts"]]
    sec = sum(j["seconds"] for j in rows)
    draws = len(hits)*rows[0]["cfg"]["count"]
    result = dict(hits=sum(hits),draws=draws,rawFrequency=sum(hits)/draws,
                  chainsWithHits=sum(v>0 for v in hits),maxChain=max(hits),seconds=sec,
                  minWeightESS=min(j["weight"]["ESS"] for j in rows),
                  tailTau=[j["tau"]["hardMass"] if sum(j["highCounts"]) else None for j in rows],
                  minMotion=min(j["motion"]["minFrequency"] for j in rows),
                  energyESSperSecond=sum(j["seconds"]*j["energyESSperSecond"] for j in rows)/sec)
    if rows[0]["arm"]=="direct":
        entries = sum(sum(j["residence"]["entries"]) for j in rows)
        result.update(entries=entries,entriesPerSecond=entries/sec,
                      longestRun=max(j["residence"]["maxRun"] for j in rows),
                      proposalEntries=[sum(sum(j["proposalEntries"][i]) for j in rows) for i in (0,1)])
    return result


def compact(g, jobs):
    out = {"counts":{a:rates([j for j in jobs if j["arm"]==a]) for a in ARMS}}
    for a in (*ARMS,"directMinusGuide","partition"):
        out[a] = {k:v["value"]+[v["maxBlockSE"],v["lagSE"]] for k,v in g[a].items()}
        out[a]["splits"] = {k:[v["start"],v["time"]] for k,v in g[a].items() if k in DIAG}
    out["alerts"] = []
    for k in ("value","start","time"):
        x,se = g["directMinusGuide"]["hardMass"][k]
        if not se or abs(x)>2*se:
            out["alerts"].append(k+(" no SE" if not se else " >2 SE"))
    out["alerts"].extend(j["key"]+" zero hits" for j in jobs if not sum(j["highCounts"]))
    return out


def audit(path, slot, model, smoke, seen):
    payload = path.read_bytes()
    z = json.loads(payload)
    json.dumps(z,allow_nan=False)
    n,name,sha = CELLS[model]
    count,burn,reps = (64,128,1) if smoke else (4096,4096,4)
    assert z["model"]==name and z["modelSHA256"]==sha and z["smokeOnly"] is smoke
    assert z["fields"]==FIELDS and z["jointOrder"]==[a+k for a,k in JOINT]
    assert z["drawsPerArm"]==24*count*reps
    jobs = z["jobs"]
    by_seed = {j["cfg"]["seed"]:j for j in jobs}
    assert len(by_seed)==len(jobs)==4*reps and z["seeds"]==sorted(by_seed)
    for i in range(reps):
        for t in (0,1):
            for a,arm in enumerate(ARMS):
                seed = (59000000 if smoke else 58000000)+slot*10000+100*i+10*t+a
                cfg = dict(n=n,rs=31,tw=t,rep=i,seed=seed,fit=name,sha=sha,chains=12,
                           burn=burn,count=count,steps=6,step=.096 if n==64 else .081,c=3*n)
                if not a:
                    cfg.update(sigma=.04*math.sqrt(64/n),target="direct",paired=True)
                j = by_seed[seed]
                verify_job(j,cfg,a==1,seen)
                j["arm"] = arm
    close(z["seconds"],sum(j["seconds"] for j in jobs))
    result = dict(inputSHA256=hashlib.sha256(payload).hexdigest(),modelSHA256=sha,
                  seconds=z["seconds"],peakKiB=z["peakKiB"],seeds=z["seeds"])
    groups = dict(z["twists"],all=z["all"])
    assert set(groups)=={"10","11","all"}
    for t,g in groups.items():
        sub = [j for j in jobs if t=="all" or j["cfg"]["tw"]==int(t)-10]
        verify_group(g,sub)
        result[t] = compact(g,sub)
    for arm in (*ARMS,"directMinusGuide","partition"):
        for k,v in groups["all"][arm].items():
            verify_mix(v,[groups[t][arm][k] for t in ("10","11")],[.5,.5])
    for k in ("jointCovariance","deltaCovariance"):
        for i,row in enumerate(groups["all"][k]):
            for j,val in enumerate(row):
                close(val,(groups["10"][k][i][j]+groups["11"][k][i][j])/4)
    return z["program"],result


def markdown(cells):
    def fmt(v,scale=1):
        return f"{v[0]*scale:.3f} ± {v[1]*scale:.3f}" if v[1]>0 else "no SE"
    text = ["# Disjoint fluid checks at rs = 31", "",
            "Research sampling. D is Mobile, G is the corrected guide. P is the smooth partition.",
            "The primary test compares D and G probabilities of q > 30N. All probability columns use units of 10⁻⁴.",
            "Start and time split the D minus G contrast by broad minus narrow and early minus late.",
            "Errors are one chain SE. Block gives the largest SE over common block lengths.", "",
            "| Model | Twist | D | G | D − G | Block | Start | Time | Warnings |",
            "|---|---|---:|---:|---:|---:|---:|---:|---|"]
    for name,cell in cells.items():
        for t in ("all","10","11"):
            r = cell[t]
            stats = [r[k]["hardMass"] for k in (*ARMS,"directMinusGuide")]
            start,time = r["directMinusGuide"]["splits"]["hardMass"]
            text.append("| "+" | ".join([name,t,*(fmt(v,1e4) for v in stats),
                        f"{stats[-1][2]*1e4:.3f}",fmt(start,1e4),fmt(time,1e4),
                        ", ".join(r["alerts"]) or "—"])+" |")
    text += ["", "## Equal twists in µHa/e", "",
             "| Model | D energy | G energy | D − G | P energy | G balance | P balance |",
             "|---|---:|---:|---:|---:|---:|---:|"]
    for name,cell in cells.items():
        s = cell["all"]
        pairs = [s[k]["E"] for k in (*ARMS,"directMinusGuide","partition")]
        pairs += [s[k]["B"] for k in ("guide","partition")]
        text.append("| "+name+" | "+" | ".join(map(fmt,pairs))+" |")
    text += ["", "## Visits and timing", "",
             "| Model | D visits | D entries | Entries/s | Longest run | G visits | D / G seconds |",
             "|---|---:|---:|---:|---:|---:|---:|"]
    for name,cell in cells.items():
        d,g = [cell["all"]["counts"][k] for k in ARMS]
        text.append(f"| {name} | {d['hits']} | {d['entries']} | {d['entriesPerSecond']:.4f} | "
                    f"{d['longestRun']} | {g['hits']} | {d['seconds']:.0f} / {g['seconds']:.0f} |")
    text += ["", "Each arm saved 393,216 draws per model. Raw G visits follow a different law.",
             "Warnings mark absolute tail contrasts above two chain SEs or missing empirical precision.",
             "Sparse clustered visits can understate uncertainty. P reuses both arms.",
             "Direct balance and its hard-tail component have divergent variance near regular simple nodes.",
             "Keep those JSON errors descriptive. These diagnostics do not resolve a phase boundary."]
    return "\n".join(text)+"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--out",type=Path,help="output prefix, defaults to DATA/tail_summary")
    parser.add_argument("--smoke",action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    seen, cells, program = set(), {}, None
    for slot,name in enumerate(CELLS):
        path = args.data/("tailpair_"+name+("_smoke" if args.smoke else "")+".json")
        hashes,cells[name] = audit(path,slot,name,args.smoke,seen)
        assert set(hashes)=={"motion/tailpair.py","motion/mobile.py","motion/refitguide.py",
                             "grid/umbrella.py","guide31/stats31.py"}
        assert all(len(h)==64 and int(h,16)>=0 for h in hashes.values())
        assert program is None or hashes==program, "mixed source manifests"
        program = hashes
    total = 12 if args.smoke else 48
    assert len(seen)==13*total
    if args.smoke:
        print("Smoke only. Three archives, 12 jobs and 144 unique paths checked. No physics output.")
        return
    prefix = args.out or args.data/"tail_summary"
    result = dict(program=program,uniqueSeeds=total,uniqueChains=12*total,
                  columns=["estimate","chainSE","maxBlockSE","lagSE"],splitOrder=["start","time"],
                  warning="Direct B, hardB, tailB and Zratio SEs are descriptive. P shares both arms.",
                  cells=cells)
    files = {Path(str(prefix)+".json"):json.dumps(result,allow_nan=False,separators=(",",":"))+"\n",
             Path(str(prefix)+".md"):markdown(cells)}
    for p in files:
        if p.exists():
            raise FileExistsError(f"Choose a fresh --out prefix. Already present: {p}")
    for p,body in files.items():
        with p.open("x",encoding="utf8") as stream:
            stream.write(body)
        print(p)


if __name__=="__main__":
    main()
