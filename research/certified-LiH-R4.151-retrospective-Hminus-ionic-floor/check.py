#!/usr/bin/env python3
"""Replay exact endpoint arithmetic from immutable prior certificates; no solve."""
import hashlib
import json
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O; validation assertions are required.")

repo = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path.cwd()
H = "38e28cd075929d8ae3f352027a8105283f3618b3"
HROOT = "research/Hminus-angular-LiH-ionic-transfer-nonwin/"
P = {
 "H_readme": (H,HROOT+"README.md","2242c25a8d4d6bee55db00a65364cd532ad91c6c"),
 "H_peer": (H,HROOT+"peer-result/PEER-RESULT.json","ef281323afea9983f66012eb6432be09f30eefd3"),
 "H_compare": (H,HROOT+"Hminus_angular_LiH_peer_fresh_capsule/COMPARE.json","136caa272cd25a571089f3ef63322f459c9c4b63"),
 "historical_channel": ("ff662acfa5d44ef68e9bede730ad5e39eb3df7a5","research/certified-LiH-R4.151-separated-Li-plus-H-minus-channel/independent/README.md","12988e48513aa73b8f0d06380f0398896ab8f269"),
 "active_Li": ("fc0b8da6e9d14c1ead8483b4693df3de437a64ba","research/certified-Li-auxiliary-ionization-Hylleraas-residual/COMPARE.md","8902ebeff0aefbb5ab13b031f1be6d5dc0195415"),
 "active_U": ("23daaf87d2de49b81beabe4fbfdc12661a872253","research/certified-LiH-R4.151-fixed-aggregate-width-comparison/independent/README.md","957970410507ab91d39cbb74414089f8ac1366d4"),
}
def read(k):
    commit,path,blob=P[k]
    data=subprocess.check_output(["git","-C",str(repo),"show",commit+":"+path])
    got=hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()
    if got!=blob: raise ValueError((k,"wrong pinned blob",got))
    return data.decode()
sources={k:read(k) for k in P}
p=json.loads(sources["H_peer"]);a=json.loads(sources["H_compare"])
h=F(p["gates"]["energy_floor_tick"])
assert h==F(a["energy_floor"])==F("-0.528810685549")
assert F(p["gates"]["energy_floor"]) >= h
assert p["gates"]["energy_gate"] is False and p["gates"]["angular_gate"] is False
assert a["exact_N_H_mu_equal"] and a["same_final_ticks_and_gates"]
assert a["molecular_transfer"] is False
hist=sources["historical_channel"];activeLi=sources["active_Li"];activeU=sources["active_U"]
for s in ["906cd54b0b2bd4d18f0bb3c036781ede4e20d474","R4151/1000","7.948349049728","7.292776419183","5/8","liminf","No neutral/all-channel binding"]:
    assert s in hist,s
for s in ["7.280131107619","Independently certified Li+"]: assert s in activeLi,s
for s in ["906cd54b0b2bd4d18f0bb3c036781ede4e20d474","R4151/1000","7.997351943939","Use author conservative"]: assert s in activeU,s
old=F("-0.625");intended=F("-0.52780")-old
gain=h-old
assert gain==F("0.096189314451") and h<F("-0.52780")  # fails locked floor: h < −.52780
def tick(x):
    v=x*10**12
    assert v.denominator==1
    q=v.numerator
    return ("-" if q<0 else "")+str(abs(q)//10**12)+"."+str(abs(q)%10**12).zfill(12)
pairs={}
for k,L,U,oldmargin,newmargin in [
 ("historical","-7.292776419183","-7.948349049728","0.030572630545","0.126761944996"),
 ("active","-7.280131107619","-7.997351943939","0.092220836320","0.188410150771")
]:
    L,U=F(L),F(U)
    t0,t1=L+old,L+h
    m0,m1=t0-U,t1-U
    assert m0==F(oldmargin) and m1==F(newmargin) and m1-m0==gain
    assert m0>0 and m1>0
    key="historical_margin_unchanged" if k=="historical" else "active_margin_unchanged"
    assert all(F(v)==m0 for v in a[key])
    pairs[k]={"Li_plus_lower":tick(L),"LiH_upper":tick(U),"old_H_minus_floor":tick(old),"reused_H_minus_floor":tick(h),"old_ionic_threshold_floor":tick(t0),"new_ionic_threshold_floor":tick(t1),"old_margin":tick(m0),"new_margin":tick(m1),"gain":tick(gain)}
print(json.dumps({"status":"PASS retrospective exact endpoint arithmetic; original NONWIN unchanged",
  "units":"total Ha",
  "source_pins":{k:dict(zip(("commit","path","blob"),v)) for k,v in P.items()},
  "pairs":pairs,"target_gain":tick(intended),"retained_fraction":str(gain/intended),
  "scope":"specified separated Li+ + H- ionic channel only; no new energy or neutral/all-channel binding or ionic occupation"},indent=2,sort_keys=True))
