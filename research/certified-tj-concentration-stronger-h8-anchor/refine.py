from fractions import Fraction as F
import hashlib,io,contextlib,json,zlib,base64,sys
from pathlib import Path
if len(sys.argv)==2:source=Path(sys.argv[1]).read_text()
else:source=SOURCE
assert hashlib.sha256(source.encode()).hexdigest()=="eda3dc59bba73a060bb45bd817ac1aed56df16a60ef47ef1d1b815edc2e52088"
OLDLINE="U={r['h']:F(r['anchor']) for r in ROWS}"
STRONG="-46437144765303503770166096478749893656425875404/1200187357718503033125847703207670732349875625"
assert source.count(OLDLINE)==1
def replay(code):
 buf=io.StringIO();ns={'__name__':'__main__'}
 with contextlib.redirect_stdout(buf):exec(compile(code,"frozen-thermal-verify.py","exec"),ns)
 log=buf.getvalue();a=next(l[6:]for l in log.splitlines()if l.startswith("ARMOR "))
 raw=zlib.decompress(base64.b64decode(a))
 return hashlib.sha256(raw).hexdigest(),json.loads(raw),ns["ROWS"]
oldsha,old,R=replay(source)
assert oldsha=="b1239fbcb953b2dc30a53068734ab1bffdbdeff296d13f8cc636a1e3a26f6a90"
newsha,new,_=replay(source.replace(OLDLINE,OLDLINE+"\nU[8]=F("+repr(STRONG)+")"))
assert old["global_moments"]==new["global_moments"] and old["thresholds"]==new["thresholds"]
assert len(old["thermal"])==len(new["thermal"])==264
ground=[]
for a in R:
 if a["h"]!=8:continue
 L=F(a["floor"]);oldU=F(a["anchor"]);U=F(STRONG);B=a["B"]
 def cap(g):return F(B)/(B+g*g)if g>0 else F(1)
 o=cap(L-oldU);n=cap(L-U)
 assert o==F(a["cap"]) and n<=o
 ground.append(dict(h=8,fams=a["fams"],floor=a["floor"],B=B,old_U=str(oldU),new_U=str(U),old_cap=str(o),new_cap=str(n),old1e9=str((o*10**9).__ceil__()),new1e9=str((n*10**9).__ceil__()),strict=n<o))
rows=[]
for a,b in zip(old["thermal"],new["thermal"]):
 assert a["idx"]==b["idx"] and a["T"]==b["T"] and a["p0"]==b["p0"] and a["rel_L"]==b["rel_L"] and a["above_uniform"]==b["above_uniform"]
 if a["h"]==14:assert a==b;continue
 assert F(b["upper_exact"])<=F(a["upper_exact"]) and F(b["p_U"])<=F(a["p_U"])
 rows.append(dict(idx=a["idx"],h=8,fams=a["fams"],T=a["T"],old_p_U=a["p_U"],new_p_U=b["p_U"],old_rel_U=a["rel_U"],new_rel_U=b["rel_U"],old_cut_k=a["rank_cut_k"],new_cut_k=b["rank_cut_k"],new_denom=b["denom_source"],strict=F(b["p_U"])<F(a["p_U"]),rescued=F(a["p_U"])==1 and F(b["p_U"])<1))
changed=[]
for a,b in zip(old["named_comparisons"],new["named_comparisons"]):
 if a["h"]==14:assert a==b;continue
 if a["status"]!=b["status"]:changed.append(dict(idx=a["idx"],cold=a["cold"],hot=a["hot"],old=a["status"],new=b["status"]))
raw=json.dumps(dict(old_full_sha=oldsha,new_full_sha=newsha,ground=ground,thermal=rows,changed_named=changed),sort_keys=True,separators=(',',':')).encode()
print("REFINEMENT_SHA256",hashlib.sha256(raw).hexdigest(),len(raw))
print("ROWS",raw.decode())
print("SUMMARY",json.dumps(dict(ground_strict=sum(a["strict"]for a in ground),thermal_strict=sum(a["strict"]for a in rows),rescued=sum(a["rescued"]for a in rows),named_changes=len(changed),old_nonwin=sum(F(a["old_p_U"])==1 for a in rows),new_nonwin=sum(F(a["new_p_U"])==1 for a in rows)),sort_keys=True))
