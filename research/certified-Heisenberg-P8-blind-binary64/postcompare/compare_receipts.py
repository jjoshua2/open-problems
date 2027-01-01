"""Read-only exact postcomparison of frozen independently reviewed P8 receipts. No target evaluator."""
from pathlib import Path
import hashlib,json,subprocess,csv,io,re
from fractions import Fraction as F
from decimal import Decimal,localcontext
P=Path("P8-blind-precision-20270101")
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_bytes())
def ck(x,msg):assert x,msg
def manifest(base,name,closure=False):
 p=base/name;lines=p.read_text().splitlines();m={}
 for l in lines:
  h,n=l.split("  ",1);q=base/n;ck(re.fullmatch("[0-9a-f]{64}",h) and not q.is_symlink() and q.is_file() and n not in m and sha(q)==h,"manifest "+name+" "+n);m[n]=h
 ck(list(m)==sorted(m),"sorted manifest")
 if closure:ck(set(m)=={str(q.relative_to(base)) for q in base.rglob("*") if q.is_file()}-{name},"complete final inventory")
 return {"sha256":sha(p),"entries":len(m)}
def frac(v):return F(v)
def decimal(v,n=60):
 with localcontext() as c:c.prec=n;return str(Decimal(v.numerator)/Decimal(v.denominator))
def dec_word(word,p):
 w=int(word,16);f,e=(23,8) if p==32 else (52,11)
 sign=-1 if w>>(f+e) else 1;ex=(w>>f)&((1<<e)-1);man=w&((1<<f)-1)
 ck(0<ex<(1<<e)-1,"normal finite word")
 shift=ex-((1<<(e-1))-1)-f
 return sign*F((1<<f)+man)*(F(2)**shift)
cfg=load(P/"ROOT-PRELOCK.json");ck(cfg["root_source_sha"]==sha(P/"root-run.py") and cfg["root_source_review_sha"]==sha(P/"ROOT-SOURCE-REVIEW.md") and cfg["staging_manifest_sha"]==sha(P/"STAGING.sha256"),"root config pins")
man={"staging":manifest(P/"staging","../STAGING.sha256")};pins={}
for lane,terminal in (("A","PROPOSAL-FINAL.sha256"),("B","PRECOMPARE-FINAL.sha256")):
 d=P/lane
 man[lane]={k:manifest(d,k,k==terminal) for k in ("GENERIC-FINAL.sha256","MATRIX-FINAL.sha256",terminal)}
 ck(sha(d/"checker.py")==cfg["source_pins"][lane] and sha(d/"SOURCE-REVIEW.md")==cfg["review_pins"][lane],"lane source pins")
 pins[lane]={"checker":sha(d/"checker.py"),"review":sha(d/"SOURCE-REVIEW.md")}
 ck(man[lane][terminal]["entries"]==len([p for p in d.rglob("*") if p.is_file()])-1,"final exact file count")
rootreviews={}
for phase in ("MATRIX","ISOLATE","VERIFY"):
 r=load(P/f"ROOT-{phase}-REVIEW.json");begin=load(P/f"ROOT-{phase}-BEGIN.json")
 ck(r["status"]=="PASS" and r["phase"]==phase.lower() and r["root_prelock_sha"]==sha(P/"ROOT-PRELOCK.json") and r["claim_commit"]==cfg["claim_commit"] and r["audit"]==cfg["audit"] and r["source_pins"]==cfg["source_pins"] and r["review_pins"]==cfg["review_pins"] and r["review_note_sha"]==sha(P/f"ROOT-{phase}-REVIEW.md") and begin["phase_review_sha"]==sha(P/f"ROOT-{phase}-REVIEW.json"),"root review/custody")
 rootreviews[phase]={"note":r["review_note_sha"],"review":sha(P/f"ROOT-{phase}-REVIEW.json"),"bindings":r["bindings"]}
gf={l:man[l]["GENERIC-FINAL.sha256"]["sha256"] for l in ("A","B")};mf={l:man[l]["MATRIX-FINAL.sha256"]["sha256"] for l in ("A","B")}
af=man["A"]["PROPOSAL-FINAL.sha256"]["sha256"];bf=man["B"]["PRECOMPARE-FINAL.sha256"]["sha256"]
ck(rootreviews["MATRIX"]["bindings"]=={"generic_finals":gf} and rootreviews["ISOLATE"]["bindings"]=={"matrix_finals":mf} and rootreviews["VERIFY"]["bindings"]=={"matrix_finals":mf,"author_proposal_final":af,"author_proposal_sha":sha(P/"A/PROPOSAL.jsonl")},"phase review chain")
vr=load(P/"ROOT-VERIFY-RESULT.json");ck(vr=={"status":"PASS_AWAITING_INDEPENDENT_POSTCOMPARE","author_final":af,"peer_final":bf,"matrix_finals":mf,"proposal_sha":sha(P/"B/PROPOSAL.json")},"root final bind")
resources={}
for l,ph,out in [("A","GENERIC","GENERIC.jsonl"),("A","MATRIX","MATRIX.json"),("A","ISOLATE","PROPOSAL.jsonl"),("B","GENERIC","GENERIC.jsonl"),("B","MATRIX","MATRIX.json"),("B","VERIFY","VERIFY.jsonl")]:
 d=P/l;r=load(d/(ph+"-root-receipt.json"));m=load(d/(ph+"-monitor.json"));auth=load(d/(ph+"-AUTH.json"));pre=manifest(d,ph+"-PRELOCK.sha256")
 st,h=cfg["clocks"][l]["start"],cfg["clocks"][l]["hard"]
 ck(all(r[k]==v for k,v in m.items()) and r["status"]=="PASS" and r["exit"]==r["exit_code"]==0 and r["guard_stop"] is None and not r["remaining_active_pgid_members"] and r["lane"]==l and r["phase"]==ph.lower(),"native receipt")
 ck(r["start"]==auth["start"]==st and r["hard"]==auth["hard"]==h and h-st==600 and r["cap_cpu"]==auth["cap_cpu"]==cfg["cpu"][l] and st*10**9<r["ended_epoch_ns"]<h*10**9,"original clocks")
 ck(r["claim_commit"]==auth["claim_commit"]==cfg["claim_commit"] and r["audit"]==auth["audit"]==cfg["audit"] and r["checker_sha"]==auth["checker_sha"]==pins[l]["checker"] and r["review_sha"]==auth["review_sha"]==pins[l]["review"] and auth["prelock_sha"]==pre["sha256"],"source auth binding")
 ck(r["stdout_sha"]==sha(d/out) and r["stderr_sha"]==sha(d/(ph+".stderr")) and r["elapsed_ns"]>0 and r["sampled_process_count"]==1 and r["sampled_group_as"]<=cfg["as_bytes"] and r["sampled_group_plus_root_rss"]<=cfg["rss_bytes"] and r["child_hwm"]<=cfg["rss_bytes"] and r["scratch"]<cfg["evidence_bytes"],"resource/raw custody")
 ck(r["argv"][-1]=="ROOT-"+auth["status"] and r["argv"][-3]==sha(d/(ph+"-AUTH.json")),"auth token argument")
 resources[l+"_"+ph]={k:r[k] for k in ("start","hard","ended_epoch_ns","elapsed_ns","sampled_group_as","sampled_group_plus_root_rss","child_hwm","scratch","stdout_sha","stderr_sha")}
a=load(P/"A/MATRIX.json");b=load(P/"B/MATRIX.json");p=load(P/"A/PROPOSAL.jsonl");relay=load(P/"B/PROPOSAL.json");q,term=[json.loads(l) for l in (P/"B/VERIFY.jsonl").read_text().splitlines()]
for r,l in ((a,"A"),(b,"B"),(p,"A"),(q,"B")):ck(r["claim"]==cfg["claim_commit"] and r["audit"]==cfg["audit"] and r["checker_sha"]==pins[l]["checker"],"raw identity")
ck(p["auth_sha"]==sha(P/"A/ISOLATE-AUTH.json") and p["prelock_sha"]==sha(P/"A/ISOLATE-PRELOCK.sha256") and p["matrix_sha"]==sha(P/"A/MATRIX.json") and p["peer_matrix_final_sha"]==mf["B"],"author proposal binding")
va=load(P/"B/VERIFY-AUTH.json")
ck(va["proposal_sha"]==sha(P/"B/PROPOSAL.json") and va["own_matrix_final_sha"]==mf["B"] and va["author_matrix_final_sha"]==mf["A"] and va["matrix_review_sha"]==rootreviews["ISOLATE"]["review"],"peer verify auth binding")
ck(q["matrix_sha"]==term["matrix_sha"]==sha(P/"B/MATRIX.json") and q["proposal_sha"]==term["proposal_sha"]==sha(P/"B/PROPOSAL.json") and q["author_proposal_sha"]==relay["author_proposal_sha256"]==sha(P/"A/PROPOSAL.jsonl"),"peer proposal/matrix custody")
ck(set(relay)=={"status","claim_commit","author_proposal_sha256","lower","upper","singleton","bits"} and relay["claim_commit"]==cfg["claim_commit"] and relay["status"]=="FROZEN-PROPOSAL","closed relay")
# Matrix comparison only, not construction or recurrence.
basisA=a["basis"];basisB=b["basis"];masks=[x for x in range(256) if x.bit_count()==4]
ck(basisA==masks and basisB==list(reversed(masks)) and len(masks)==70,"complete basis mapping")
pos={x:i for i,x in enumerate(basisB)};perm=[pos[x] for x in basisA];A=a["H"];B=b["block_H"];H=b["full_H"]
ck(len(A)==len(B)==70 and all(len(i)==70 for i in A+B) and len(H)==256 and all(len(i)==256 for i in H),"matrix dimensions")
ck(all(type(A[i][j]) is int and A[i][j]==B[perm[i]][perm[j]]==H[basisA[i]][basisA[j]] for i in range(70) for j in range(70)),"4900 exact mapped entries")
ck(all(not H[i][j] or i.bit_count()==j.bit_count() for i in range(256) for j in range(256)),"full magnetization conservation")
ck(all(type(x) is int for row in H for x in row) and all(H[i][j]==H[j][i] for i in range(256) for j in range(256)),"full exact symmetric matrix")
ring={(i,(i+1)%8) for i in range(8)}
ck({tuple(sorted(x)) for x in a["edges"]}=={tuple(sorted(x)) for x in b["bonds"]}=={tuple(sorted(x)) for x in ring} and len(a["edges"])==len(b["bonds"])==8 and a["units"]==[["Pauli_total",1],["SS_total",4],["SS_per_site",32]],"literal ring and units")
iso=p["proof"]["isolation"];L=F(iso["L"]);U=F(iso["U"])
ck(L==F(relay["lower"])==F(q["interval"][0])==F(q["proof"]["lower"]["endpoint"]) and U==F(relay["upper"])==F(q["interval"][1])==F(q["proof"]["upper"]["endpoint"]) and iso["singleton"]==relay["singleton"] is None and 0<U-L<=F(1,2**110),"exact two-sided common width")
ck(p["proof"]["Cayley_Hamilton_zero"] is True and len(iso["steps"])==128 and iso["final_certificate"]["lower"]["V"]==iso["initial_left"]["V"] and iso["final_certificate"]["upper"]["V"]<iso["final_certificate"]["lower"]["V"],"author frozen minimum root proof")
lo,hi=q["proof"]["lower"],q["proof"]["upper"];ck(lo["SPD"] is True and hi["SPD"] is False and lo["signs"]==[1]*70 and hi["signs"]==[1]*69+[-1] and hi["first_nonpositive"]==70 and len(lo["minors"])==len(hi["minors"])==70 and all(int(x)>0 for x in lo["minors"]) and all(int(x)>0 for x in hi["minors"][:-1]) and int(hi["minors"][-1])<0,"peer strict determinant signs")
cells={}
for ar,(an,bn,d) in zip(p["proof"]["precision"]["rows"],(("Pauli_total","pauli_total",1),("SS_total","physical_total",4),("SS_per_site","physical_per_site",32))):
 ck(ar["representation"]==an and ar["divisor"]==d,"scale mapping")
 cells[bn]={}
 for bits in (32,64):
  kind=f"binary{bits}";aa=ar[kind];bb=q["rounding"]["cells"][bn][kind];word=relay["bits"][bn][kind];n=int(word,16);v=dec_word(word,bits)
  # All six negative normal, lower numeric neighbor has incremented bit word.
  ck(v<0 and aa["bits"]==bb["word"]==word,"common negative word")
  lw=f"{n+1:0{bits//4}x}";uw=f"{n-1:0{bits//4}x}";vl=dec_word(lw,bits);vu=dec_word(uw,bits)
  lmid=(vl+v)/2;umid=(v+vu)/2;ls=L/d;us=U/d;lm=ls-lmid;um=umid-us
  ck(lm>0 and um>0 and aa["strict"] is bb["strict"] is True,"strict cell")
  ck(aa["lower_adjacent"]==lw and aa["upper_adjacent"]==uw and F(aa["value"])==F(bb["center"])==v and list(map(F,bb["adjacent"]))==[vl,vu] and [F(aa["lower_midpoint"]),F(aa["upper_midpoint"])]==list(map(F,bb["cell"]))==[lmid,umid] and [F(aa["L"]),F(aa["U"])]==list(map(F,bb["interval"]))==[ls,us] and [F(aa["lower_margin"]),F(aa["upper_margin"])]==list(map(F,bb["margin"]))==[lm,um] and F(bb["scale"])==F(1,d),"all six exact cell fields")
  cells[bn][kind]={"word":word,"value":str(v),"display":decimal(v),"midpoints":[str(lmid),str(umid)],"margins":[str(lm),str(um)]}
ck(p["proof"]["precision"]["primary_FP32"] is p["proof"]["precision"]["stretch_FP64"] is q["rounding"]["binary32"] is q["rounding"]["binary64"] is term["primary_pass"] is term["stretch_pass"] is True,"both precision gates")
# Only here access existing registered broad lower; both independent terminal proof reviews already passed.
repo="qmbl-index-approved-20261231"
def git_show(path):return subprocess.check_output(["git","-C",repo,"show","HEAD:"+path]).decode()
head=subprocess.check_output(["git","-C",repo,"rev-parse","HEAD"]).decode().strip();ck(head=="7f740de1fe3a1a4b0a2d6a67b05a9da8c8978e7e","coordinator HEAD")
csvtext=git_show("BEST_CERTIFIED_LOWER_BOUNDS.csv");rows=[r for r in csv.reader(io.StringIO(csvtext)) if r[0]=="Heisenberg/chain_8_P"];ck(len(rows)==1 and rows[0][6]=="SPIN118-LOCAL-COVER","unique active baseline")
baseline=F(rows[0][2]);per=F(rows[0][1]);ck(baseline==32*per and int(rows[0][5])==32 and L>baseline,"units and material improvement")
ck("Heisenberg/chain_8_P" not in git_show("CERTIFIED_FINITE_VARIATIONAL_UPPERS.md"),"no explicit registered upper")
result=dict(scope="finite P8 only; exact enclosure, not an algebraic closed form or phase claim",claim=cfg["claim_commit"],audit=cfg["audit"],root_prelock_sha=sha(P/"ROOT-PRELOCK.json"),root_final_sha=sha(P/"ROOT-VERIFY-RESULT.json"),source_pins=pins,manifests=man,review_chain=rootreviews,resources=resources,matrix_compare=dict(entries=4900,full_entries=65536,full_nnz=b["full_nnz"],block_nnz=b["block_nnz"],permutation=perm),interval=dict(pauli_total=[str(L),str(U)],physical_total=[str(L/4),str(U/4)],physical_per_site=[str(L/32),str(U/32)],display_pauli_total=[decimal(L),decimal(U)],display_physical_total=[decimal(L/4),decimal(U/4)],display_physical_per_site=[decimal(L/32),decimal(U/32)],width=str(U-L),width_display=decimal(U-L)),precision=cells,registry=dict(index=head,proof_key=rows[0][6],prior_pauli_total=str(baseline),prior_physical_per_site=str(per),new_gain_pauli_total=str(L-baseline),new_gain_pauli_display=decimal(L-baseline),new_gain_physical_per_site=str(L/32-per),new_gain_per_site_display=decimal(L/32-per),explicit_upper_previously=False),classification="PASS_PRIMARY_FP32_AND_STRETCH_FP64",source_result_sha={"A_matrix":sha(P/"A/MATRIX.json"),"B_matrix":sha(P/"B/MATRIX.json"),"A_proposal":sha(P/"A/PROPOSAL.jsonl"),"B_relay":sha(P/"B/PROPOSAL.json"),"B_verify":sha(P/"B/VERIFY.jsonl")})
print(json.dumps(result,sort_keys=True,indent=2))
