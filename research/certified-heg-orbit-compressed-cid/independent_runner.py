
# Run from workspace containing both old exact package directories and current artifact directory (argument).
from pathlib import Path
import sys,json
P0=Path(sys.argv[1] if len(sys.argv)>1 else ".")
config=[("sc1","sc","1","sc1.log",38,3,251,14),("sc05","sc","05","sc05.log",38,3,251,14),("p05","p","0.5","planar05.log",18,2,197,64),("p01","p","0.1","planar01.log",18,2,197,64)]
core=(P0/"independent_core.py").read_text()
I=json.loads((P0/"independent_inputs.json").read_text())
for key,d,tag,log,N,D,K,C in config:
    name="verify_sc.py" if d=="sc" else "verify_planar.py"
    prefix=(P0/name).read_text().split("N="+str(N)+";")[0]
    sys.argv=["audit",tag]
    inp=I[key]
    scope={"N":N,"D":D,"K":K,"C":C,"SELECTED":inp["selected"],"EXPECTED":inp["expected"],"PREVLOW":inp["prevlow"],"PREVUP":inp["prevup"]}
    exec(prefix,scope)
    exec(core,scope)
