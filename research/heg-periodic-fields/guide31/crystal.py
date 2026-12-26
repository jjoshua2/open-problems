"""Fresh jittered pinned HMC. Keep original and bounded shift estimates."""
import hashlib
import os
import sys
from pathlib import Path
from campaign import config, generate
from bounded import remeasure
from integrity import inspect
from plane import data


def job(rep, t):
    assert rep in (3,4,5) and t in (0,1)
    d=config("C",128,31,t,"T")
    d.update(name=f"guide31C{rep}t1{t}", seed=2600000+rep*10000+100*t,
             burn=1920, count=8192, step=(.094,.089,.096)[rep-3],
             leaps=7 if rep==4 else 6, jitter=.2)
    return d


def run(rep, t):
    d=job(rep,t)
    pin="ae996b12aff3f5e1c7a1d9d238516dd79d0e7b8063b56bba05dd64d4cd759417"
    path=Path("day/data",d["fit"]+".json")
    assert hashlib.sha256(path.read_bytes()).hexdigest()==pin
    key=generate(d)
    checked=inspect(key)
    assert checked["modelSHA256"]==pin and data(key)["valid"]
    os.environ["HEG_REPLAY"]="1"
    remeasure(key)
    print("valid",key,checked,flush=True)


if __name__=="__main__":
    for t in (0,1):
        run(int(sys.argv[1]),t)
