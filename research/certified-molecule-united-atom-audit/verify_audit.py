#!/usr/bin/env python3
"""Offline exact replay of the molecular transfer and spin-specific refinement.
Run with Python >=3.10 and SymPy; all exact arithmetic is rational.
Official files were fetched from the pinned source commit; this script verifies the captured
full Git object hashes. A future verifier must obtain those hashes from the trusted repo.
"""
import argparse, csv, hashlib, json, sys
from collections import Counter
from decimal import Decimal
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT/"inputs"))
from independent_atom import verify as verify_atom
SOURCE_COMMIT = "8f93cdc52874c5da118c520485f6ce9b5d2eda16"
PROOF_COMMIT = "062eb319e6a77574bde680c197199c8fd28125a3"
D = 10**12
SYMBOLS = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar".split()

def require(x, context):
    if not x:
        raise ValueError(context)

def load(name):
    return json.loads((ROOT/"inputs"/name).read_text())

def github_blob(data):
    return hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()

def official(i,sha):
    data=(ROOT/"official"/(i+".json")).read_bytes()
    require(github_blob(data)==sha,("sha",i))
    raw=data.decode("utf-8")
    row=json.loads(raw,parse_float=Decimal)
    require(row["instance_id"]==i,("instance id",i))
    require(row["boundary"]=="O",("boundary",i))
    return row,raw

def lower_inverse_distance(d):
    # Independent binary search instead of original isqrt or Decimal proposal.
    require(d>0,"nonpositive squared distance")
    lo,hi=0,1
    while hi*hi*d<=D*D:
        hi*=2
    while hi-lo>1:
        mid=(hi+lo)//2
        if mid*mid*d<=D*D:lo=mid
        else:hi=mid
    require(lo*lo*d<=D*D<hi*hi*d,"range failed")
    return lo

def orbital_floor_sum(w,s):
    Z,N=w["Z"],w["N"]
    nu,nd=(N+s)//2,(N-s)//2
    require(nu+nd==N and nu-nd==s and nd>=0,("invalid N or spin",N,s))
    vals=[]
    keys=set()
    for l,j,v,_ in w["levels"]:
        require(0<=l<4 and 0<=j<4-l and (l,j) not in keys,("invalid level",l,j))
        keys.add((l,j))
        vals.extend([F(v)]*(2*l+1))
    require(len(keys)==10,"missing level")
    vals.extend([F(-Z*Z,50)]*N)
    vals.sort()
    return sum(vals[:nu])+sum(vals[:nd])

def scalar_constant(w):
    method=w["method"]
    if method=="single":
        k,q=F(w["kappa"]),F(w["q"])
        require(k>0 and q>=F(1,2),"bad scalar mode")
        return -F(2718,1000)*k*q*q/2
    if method=="multi":
        nodes=[(F(b),F(t)) for b,t in w["nodes"]]
        qs=[F(q) for q in w["q"]]
        require(len(nodes)==len(qs),"node/Q count")
        left=F(0)
        c=F(0)
        for (b,t),q in zip(nodes,qs):
            require(b>0 and t==left+b/2 and q>=F(1,2),"invalid Laplace cell")
            left+=b;c-=b*q*q/2
        return c
    require(method=="angular","unknown method")
    t0=F(w["k0"])
    qs=[F(q) for q in w["q"]]
    nodes=[(F(b),F(t)) for b,t in w["angular_nodes"]]
    require(t0>0 and len(qs)==len(nodes)+1 and min(qs)>=F(1,2),"bad angular metadata")
    c=-F(2718,1000)*t0*qs[0]**2/2
    left=F(0)
    for (b,t),q in zip(nodes,qs[1:]):
        right=4*t/3 if left==0 else 2*left
        require(b>0 and right>left and b==(right**3-left**3)/6 and t==3*(right**4-left**4)/(4*(right**3-left**3)),"invalid angular quadrature")
        left=right;c-=b*q*q/(2*t*t)
    return c

def replay():
    data={r["id"]:r for r in load("molecule_raw_params.json")}
    prior={r["instance"]:r for r in csv.DictReader((ROOT/"inputs/current_registry.csv").open())}
    floors=load("atomic_floors.json")
    src={r["id"]:r for r in load("atomic_batch_results.json")}
    rows=load("united_registered.json")
    expected={a["id"] for a in rows}
    require(len(data)==217 and len(expected)==len(rows)==213 and expected==set(prior),"incorrect scope")
    for i,record in data.items():
        require(record["source_commit"]==SOURCE_COMMIT,("source commit",i))
        row,raw=official(i,record["source_sha"])
        require(record["raw_params"] in raw,("literal params",i))
        p=json.loads(record["raw_params"],parse_float=Decimal)
        require(p==row["params"],("params mismatch",i))
        require(row["model"]=="Molecule" and row["lattice"]=="molecule",("model",i))
        require(row["n_electrons"]==record["N"]==p["N_up"]+p["N_dn"],("N",i))
        require(record["spin"]==p["N_up"]-p["N_dn"],("spin",i))
        require(row["n_sites"]==len(p["geometry"]),("nuclei count",i))
        require(not any(p.get(key) for key in ("variant","frozen_core","pseudopotential")),("variant",i))
        require(sum(SYMBOLS.index(g["el"])+1 for g in p["geometry"])==record["Z"],("Z",i))
        require(record["Z"]-record["N"]==p["charge"],("charge",i))
    print("PASS official pinned inputs: 217 full Git blob hashes, exact parameter literals and metadata",flush=True)

    unique={}
    by_key={}
    for a in floors:
        w=src[a["source_id"]] if a.get("source_id") else a["witness"]
        b=w["best"];key=(a["Z"],a["N"],a["atomic_spin"])
        require((b["Z"],b["N"],b["spin"][0]-b["spin"][1])==key,("atomic sector",key))
        require(sum(b["spin"])==a["N"] and min(b["spin"])>=0,("atom N",key))
        if a.get("source_id"):
            r,_=official(a["source_id"],a["source_sha"])
            p=r["params"]
            require(w["sha"]==a["source_sha"] and p["basis"]=="none",("atom hash or basis",key))
            require(r["model"]=="Atom" and r["lattice"]=="atom" and r["n_sites"]==1 and r["n_electrons"]==a["N"],("atom metadata",key))
            require(p["Z"]==a["Z"] and [p["N_up"],p["N_dn"]]==b["spin"],("atom Z or spin",key))
        require(F(a["bound"])==F(b["certified"])==orbital_floor_sum(b,a["atomic_spin"])+scalar_constant(b),("atomic floor",key))
        if key not in unique:
            checked=verify_atom(w)
            require(F(checked["certified"])==F(a["bound"]),("atomic replay",key))
            unique[key]=checked
        require(a["atomic_spin"]<=a["spin"] and (a["spin"]-a["atomic_spin"])%2==0,("spin transfer",key))
        by_key[a["Z"],a["N"],a["spin"]]=(a,w)
    print("PASS atomic witnesses:",len(unique),"sectors,",sum(x["exact_determinant_checks"] for x in unique.values()),"exact determinant checks",flush=True)

    pairs=0
    refinements=[]
    gains=Counter()
    refined_witnesses={}
    for x in rows:
        i=x["id"];m=data[i];p=json.loads(m["raw_params"],parse_float=Decimal)
        g=p["geometry"];zs=[1+SYMBOLS.index(y["el"]) for y in g]
        N=p["N_up"]+p["N_dn"];s=p["N_up"]-p["N_dn"];Z=sum(zs)
        require(x["source_sha"]==m["source_sha"] and x["source_commit"]==m["source_commit"],("source tie",i))
        require(x["N"]==N and x["Z"]==Z and x["basis"]==p["basis"] and x["spins"]==[p["N_up"],p["N_dn"]],("case params",i))
        req=(Z,N,s);a,w=by_key[req]
        require(a==x["atomic_floor"],("floor tie",i))
        require(sum(F(z,Z) for z in zs)==1,"convex weights")
        binary={}
        for j,k in combinations(range(len(g)),2):
            d=sum((F(a)-F(b))**2 for a,b in zip(g[j]["r"],g[k]["r"],strict=True))
            binary[j,k]=(lower_inverse_distance(d),d)
            pairs+=1
        nuclear=sum(F(k*zs[i1]*zs[i2],D) for (i1,i2),(k,d) in binary.items())
        require(nuclear==F(x["nuclear_lower_exact"]),("nuclear",i))
        require({(j,i1):(k,F(d)) for i1,j,d,k in x["nuclear_pair_certificates"]}==binary,("nuclear witnesses",i))
        total=nuclear+F(a["bound"])
        require(total==F(x["lower_total"])==N*F(x["lower_per_electron"]),("normalization",i))
        require(total==F(prior[i]["storage_total_lower_exact"]),("registry total",i))
        # Reuse the proven one-body levels, but fill the actual molecular spin sector.
        b=w["best"];atom_target=orbital_floor_sum(b,s)+scalar_constant(b)
        require(atom_target>=F(a["bound"]),("refinement lowered bound",i))
        if atom_target==F(a["bound"]):
            continue
        new_total=nuclear+atom_target
        if req not in refined_witnesses:
            # Recheck exact same orbital matrices in the target spin sector.
            atom_witness={"id":"spin-refined-"+str(Z)+"-"+str(N)+"-"+str(s),
                          "sha":w["sha"],"bare":str(F(-Z*Z*N,2)),"listed":0,
                          "best":dict(b,spin=[p["N_up"],p["N_dn"]],certified=str(atom_target))}
            checked=verify_atom(atom_witness)
            require(F(checked["certified"])==atom_target,("target-sector replay",i))
            refined_witnesses[req]={"witness":atom_witness,"independent":checked,
                                    "atomic_source":a.get("source_id")}
        delta=new_total-total
        gains[(Z,N,s,delta)]+=1
        refinements.append({"id":i,"N":N,"Z":Z,"spin":s,"source_sha":m["source_sha"],"source_commit":SOURCE_COMMIT,
            "nuclear_lower_exact":str(nuclear),"old_atomic_floor":a["bound"],
            "refined_atomic_floor":str(atom_target),"old_lower_total":str(total),
            "lower_total":str(new_total),"lower_per_electron":str(new_total/N),
            "gain_total":str(delta),"gain_per_electron":str(delta/N),
            "nuclear_pair_certificates":x["nuclear_pair_certificates"],
            "atomic_witness_key":",".join(map(str,req))})
    print("PASS independent binary-search nuclear replay:",len(rows),"rows,",pairs,"pairs; exact registry normalization",flush=True)
    require(len(refinements)==32 and len(refined_witnesses)==2,"expected 32 refinements in 2 sectors")
    print("PASS spin-specific refinements:",len(refinements),"rows",flush=True)
    for (Z,N,s,g),n in sorted(gains.items()):
        print("  ",Z,N,s,n,"gain total",g,"gain per electron",g/N,flush=True)
    witness_data={",".join(map(str,k)):v for k,v in sorted(refined_witnesses.items())}
    return sorted(refinements,key=lambda x:x["id"]),witness_data

if __name__=="__main__":
    require(sys.flags.optimize==0,"Do not run under python -O: dependent atomic checker uses assertions")
    parser=argparse.ArgumentParser()
    parser.add_argument("--write-refinement",action="store_true")
    opts=parser.parse_args()
    results,witnesses=replay()
    for name,value in (("spin_refinement.json",results),("spin_refined_atomic_witnesses.json",witnesses)):
        p=ROOT/name
        if opts.write_refinement:
            p.write_text(json.dumps(value,indent=2)+"\n")
        else:
            require(json.loads(p.read_text())==value,("saved witness mismatch",name))
    print("PASS complete audit")
