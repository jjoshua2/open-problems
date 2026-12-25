"""Additional preassigned direct confirmations of the unchanged D states."""
import argparse
from pathlib import Path
from types import SimpleNamespace
from campaign import generate, exists, config
from plane import data,out
from report import readout
from verify import save
import gas, sample2, mala

CLOSE = [(64,30),(64,31),(128,31)]
EXTRA = [(128,30),(128,32),(128,33),(64,32),(64,33)]
STAGES = "VWXYZLM"


def settings(p,n,r,t,stage):
    c=config(p,n,r,t,"T")
    i=STAGES.index(stage)
    c["seed"] += 200000+10000*i
    c["name"]=c["name"].replace("T",stage)
    if stage=="V":
        c.update(step=[.112,.143],burn=4000,count=3072,jitter=0.,leaps=7)
    else:
        scale=[1.,.95,1.02,.98,.94,1.04,1.][i]
        c.update(burn=1540,count=8192,jitter=.18 if i%2 else 0.,
                 step=c["step"]*scale,leaps=6 if i%2 else 7)
    return c


def langevin(c):
    # Independent generator, deliberately disordered vs crowded initializations.
    # Same pinned charge target as HMC. Reuse the signed shift integration.
    engine = gas if c["spin"]=="gasP" else sample2
    original=engine.sample
    def run(s,*args):
        if not hasattr(s,"grid"):
            s.grid=s.site.copy()
        return mala.draw(s,*args)
    try:
        engine.sample=run
        if engine is gas:
            gas.measure(SimpleNamespace(**c,legacy=False,algorithm="MALA",thin=7,logRamp=True))
        else:
            args=SimpleNamespace(**c,original=False,slow=False,mala=False,
                                 algorithm="MALA",thin=7,logRamp=True)
            sample2.run(args)
    finally:
        engine.sample=original
    d=data(c["name"])
    out(c["name"],dict(d,mala=True))


def campaign(stages,cells):
    for stage in stages:
        for n,r in cells:
            for p in "GC":
                for t in (0,1):
                    c=settings(p,n,r,t,stage)
                    if stage=="V" and not (exists(c["name"]) and Path("work/day/"+c["name"]+".npz").exists()):
                        langevin(c)
                    generate(c)
            save(f"direct{n}r{r}{stage}",readout(n,r,stage))


def summarize(stages,cells):
    for n,r in cells:
        save(f"direct{n}r{r}{stages}",readout(n,r,stages))


if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("stages")
    a.add_argument("--report",action="store_true")
    a.add_argument("--extra",action="store_true")
    args=a.parse_args()
    (summarize if args.report else campaign)(args.stages, EXTRA if args.extra else CLOSE)
