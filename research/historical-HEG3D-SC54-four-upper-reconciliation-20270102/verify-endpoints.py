#!/usr/bin/env python3
import json
from fractions import Fraction as F
from pathlib import Path
p=Path(__file__).parent
for r in json.loads((p/"ROWS.json").read_text())+json.loads((p/"HELD-RS15.json").read_text()):
    s=F(r["params"]["rs"])
    a=2/s-1/s**2; b=1/(2*s**2)-1/(2*s)
    assert a>0>b
    assert [F(x) for x in r["hf_coefficients"]]==[a,b]
    u=a*F(r["hf_donors"]["1"]["interval"][1])+b*F(r["hf_donors"]["0.5"]["interval"][0])
    assert u==F(r["hf_upper"])
    cluster=F(r["cluster_trial"]["U"])/s
    assert cluster==F(r["cluster_upper"])
    assert min(u,cluster)==F(r["upper_physical"])
    assert 54*F(r["upper_physical"])==F(r["upper_total"])
    assert 54*F(r["physical_lower"])==F(r["raw_lower"])
    assert F(r["physical_lower"])<=F(r["upper_physical"])<0
    print(r["id"],r["provenance"],"HOLD" if "hold_reason" in r else "ELIGIBLE")
