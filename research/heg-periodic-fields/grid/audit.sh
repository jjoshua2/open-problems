#!/bin/bash
set -euo pipefail
source grid/env.sh
research_cpu grid/order.py --selftest
research_cpu - <<'PY'
from gas import Gas
from plane import bank, np
from crowd import probe
import json
for t in (0,1):
    d=probe(Gas(128,t,'gasP','cap128',30),bank("day/gridFrozen1"+str(t))[0][:,::128])
    print(t,d["flags"],d["failedRows"])
    with open("grid/data/static1"+str(t)+".json","w") as f:
        json.dump(d,f,indent=1,allow_nan=False,default=lambda x:x.tolist())
PY
export OMP_NUM_THREADS=1
research_cpu grid/oracle.py
