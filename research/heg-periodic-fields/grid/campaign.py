"""Sequential CPU campaign with exact seeds and resumable, guarded outputs."""
from pathlib import Path
import argparse
import os
import time
from types import SimpleNamespace
import gas, sample2
from initial import label
from plane import data, bank, np
from optimize import train
from joint2 import trial
from crowd import probe
from verify import save

# (model suffix, burn, samples, leaps, jitter, stride, rate, relative ridge).
SCHEDULE = {
    "A": ("A",960,1536,7,.16,4,.68,.14),
    "B": ("B",960,1536,7,.16,4,.54,.17),
    "C": ("C",960,1536,7,.16,4,.42,.20),
    "T": ("D",1728,3584,8,.18,0,None,None),
    "U": ("D",1920,4096,7,.25,0,None,None),
}


def config(phase,n,rs,tw,stage):
    model,burn,count,leaps,jitter,_,_,_ = SCHEDULE[stage]
    idx = (16*list(SCHEDULE).index(stage) + 8*(n==128) + 2*(rs-30) + (phase=="C"))*2+tw
    step = (.099 if n==64 else .083) if phase=="G" else (.113 if n==64 else .098)
    if stage=="U":
        step *= .91
    return dict(name=label(phase,n,rs,stage)+"1"+str(tw),fit=label(phase,n,rs,model),
                n=n,rs=rs,tw=tw,spin="gasP" if phase=="G" else "polar",
                chains=12, seed=1000000+idx*100,burn=burn,count=count,step=step,
                jitter=jitter,leaps=leaps)


def exists(key):
    return Path("day/data/"+key+".json").exists()


def generate(cfg):
    name = cfg["name"]
    fluid = cfg["spin"]=="gasP"
    if not (exists(name) and Path("work/day/"+name+".npz").exists()):
        print("begin",time.asctime(time.gmtime()),cfg,flush=True)
        if fluid:
            gas.measure(SimpleNamespace(**cfg, legacy=False))
        else:
            sample2.run(SimpleNamespace(**cfg, original=False,slow=False,mala=False))
    else:
        from integrity import inspect
        inspect(name)
    d = data(name)
    for k,v in cfg.items():
        assert d["chainCount" if k=="chains" else k]==v,(name,k,v)
    assert d["valid"] and min(d["changes"])>.35*d["count"],name
    assert d["p"] == trial(d,d["fit"]).p.tolist()
    return name


def run(n,rs,phase,stage):
    keys = [generate(config(phase,n,rs,t,stage)) for t in (0,1)]
    model,_,_,_,_,stride,rate,ridge = SCHEDULE[stage]
    if stride:
        tag = label(phase,n,rs,chr(ord(model)+1))
        if not exists(tag) or os.environ.get('HEG_REFIT')=='1':
            train(tag,keys,stride=stride,rate=rate,ridge=ridge)
        assert data(tag)["train"]==keys
    else:
        tag = label(phase,n,rs,model)
    screens=[]
    for key in keys:
        d = data(key)
        s = trial(d,tag)
        x, _ = bank("day/"+key)
        x = x[:,::max(1,x.shape[1]//12)].copy()
        check = probe(s,x)
        print("stress",key,tag,check["flags"],flush=True)
        if stride:
            z = x.reshape(-1,n,2)
            pre,post = trial(d,d["fit"]).ev(z),s.ev(z)
            u = post[:,0]-pre[:,0]
            w = np.exp(2*(u-u.max()))
            check["update"] = dict(sd=u.std(),maxWeight=w.max()/w.mean(),
                ESS=w.mean()**2/(w*w).mean(),changes=int((pre[:,1]!=post[:,1]).sum()),count=len(w))
            print("step",key,check["update"],flush=True)
        screens.append(check)
    save("screen"+label(phase,n,rs,stage),screens)
    assert not any(a["flags"] for a in screens),tag
    if stride:
        assert min(a["update"]["ESS"] for a in screens)>.4,tag
    print("complete",n,rs,phase,stage,time.asctime(time.gmtime()),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stages")
    p.add_argument("--n",type=int,nargs="+",default=[64,128])
    p.add_argument("--r",type=int,nargs="+",default=[30,31,32,33])
    p.add_argument("--phases",default="GC")
    args=p.parse_args()
    for stage in args.stages:
        for n in args.n:
            for rs in args.r:
                for phase in args.phases:
                    run(n,rs,phase,stage)
