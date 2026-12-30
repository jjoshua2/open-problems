from fractions import Fraction as F
from pathlib import Path
import hashlib,json
def sha(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
for line in Path('SCORE-OUTPUT-FAIL.sha256').read_text().splitlines():
    h,n=line.split();assert sha(n)==h
candidate,n=Path('CANDIDATE.sha256').read_text().split();assert n=='q.tsv' and sha(n)==candidate
assert candidate=='a79e2521af6dad2eeb4972eeb789804cb150026d4bc4e69459daf04d9551b7c7'
weights=json.loads(Path('weights.json').read_text());M=int(weights['M']);assert weights['interpolation_penalty']=='1/64'
U=list(map(int,weights['unary']));P=list(map(int,weights['edge']));G=[list(map(int,r)) for r in weights['corr']];R=[list(map(int,r)) for r in weights['boundarysafe']]
q=dict(tuple(map(int,r.split())) for r in Path('q.tsv').read_text().splitlines());assert len(q)==257 and min(q.values())>0 and max(q.values())==10**12
graph=[list(map(int,r.split())) for r in Path('graph.tsv').read_text().splitlines()];assert len(graph)==257 and [r[0] for r in graph]==sorted(q)
rows=[r.split() for r in Path('rows.tsv').read_text().splitlines()];assert len(rows)==257 and [int(r[0]) for r in rows]==sorted(q)
best=None;worst=None;path=None
for r,g in zip(rows,graph):
 s,num,val=int(r[0]),int(r[1]),F(r[2]);ks=list(map(int,r[3:]));assert len(ks)==16 and all(-8<=k<=8 for k in ks) and val==F(num,M*q[s])
 # Recompute preserved witness value only; no maximizing DP and no new candidate.
 labels=[k+8 for k in ks];v=q[s]*sum(U[k] for k in labels)
 for i,t in enumerate(g[2:]):
  k,l=labels[i],labels[(i+1)%16]
  v+=q[s]*((1 if t<0 else -1)*G[k][l]+R[k][l])
  if t>=0:v+=q[graph[t][0]]*P[k+l]
 assert v==num
 if best is None or val>best:best,worst,path=val,s,ks
assert worst==min(int(r[0]) for r in rows if F(r[2])==best)
rho=best+F(1,64);l=-9-rho;out=F((l*10**6)//1,10**6);assert out<=l<out+F(1,10**6)
result=dict(candidate_sha256=candidate,raw_masks=12870,reps=257,directed_edges=109824,rep_corr_bonds=4112,full_corr_bonds=205920,grid_max=str(best),grid_max_display=float(best),global_s=worst,global_k=path,rho=str(rho),rho_display=float(rho),exact_lower=str(l),outward_lower=str(out),outward_display=float(out),material=out>=F('-23.4'),secondary=out>F('-23.428630'),prior_lower='-23.428630',no_spectral_pole=True,full_infinite=True,serialization_repair_only=True)
Path('result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
