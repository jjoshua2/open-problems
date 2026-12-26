"""Standard-library arithmetic replay on archived signed chain sums only."""
import json
import math
import statistics
import sys
from pathlib import Path

DATA=Path(__file__).resolve().parent/'data'


def read(k):
    return json.loads((DATA/(k+'.json')).read_text())


def close(a,b):
    assert len(a)==len(b)
    assert max(abs(v-w) for v,w in zip(a,b))<1.e-7,(a,b)


def single(k):
    j=read(k)
    rows=j["sums"]
    n=len(rows)
    assert n==j['chains']==12
    out={name:[] for name in j["forms"]}
    for i in range(n+1):
        ratios={}
        for col,name in enumerate(j["names"]):
            v,w=[math.fsum(row[col][p] for a,row in enumerate(rows) if a!=i) for p in (0,1)]
            assert w>0
            ratios[name]=v/w
        for name,form in j["forms"].items():
            out[name].append(math.fsum(ratios[q]*factor for q,factor in form.items()))
    for name,v in out.items():
        out[name]=(v[-1],statistics.pstdev(v[:-1])*math.sqrt(n-1))
        close(out[name],j['stats'][name]['value'])
    return out


def table(prefix,result,ids):
    archived=read(result)
    checks={(p,i,t):single(f"{prefix}{p}{i}t1{t}") for i in ids for p in "GC" for t in range(2)}
    def verify(z,which,tw):
        for key,phases in z.items():
            parts={}
            for p in "GC":
                q=[checks[p,i,t][key] for i in which for t in tw]
                parts[p]=(statistics.mean(u for u,e in q),math.hypot(*(e for u,e in q))/len(q))
                close(parts[p],phases[p]["value"])
            pair=(parts['G'][0]-parts['C'][0],math.hypot(parts['G'][1],parts['C'][1]))
            close(pair,phases['gap']['value'])
    verify(archived['all'],ids,(0,1))
    for i in ids:
        verify(archived['batches'][i],[i],(0,1))
    for t in range(2):
        verify(archived['twists']['1'+str(t)],ids,[t])
    print(result,len(checks),"jobs",len(archived["all"]),"fields verified")
    return archived["all"]


if __name__=='__main__':
    reps=''.join(sys.argv[1:]) or '34'
    assert reps in ('34','345')
    print("D gap",table('','gap'+reps,reps)['E']['gap']['value'])
    for ids in ('UV',reps):
        print("Pool over Smooth",*[v["value"] for v in table("transfer128r31","gain128r31"+ids,ids)['PoolOverSmooth'].values()])
    if (DATA/("cross"+reps+".json")).exists():
        for ids in ("Z",reps):
            print("Cross over Smooth",*[v["value"] for v in table("cross","cross"+ids,ids)['overSmooth'].values()])
