from fractions import Fraction as Q
import json
# All anchors at same rs2 and absolute T; matched author exact lower no separate peer cold.
W={
 "prior_own":dict(L=Q('-.820293'),mu=Q('.1442485'),R=Q('1.393858'),qualified=True),
 "credited_cross":dict(L=Q('-.81824055'),mu=Q('.1442485'),R=Q('1.393858'),qualified=True),
 "matched_norm":dict(L=Q('-.81823381'),mu=Q('.1442485'),R=Q('1.393858'),qualified=False),
 "retuned_norm":dict(L=Q('-.81741107'),mu=Q('.155007252'),R=Q('1.357688689'),qualified=True)
}
def coeff(w):
 A=w['mu']-3/(5*w['R']);C=3*w['R']**2/80;B=w['L']-A+C
 return -C,A,B # q(s)=s*f(s)
def diff(i,j):return tuple(a-b for a,b in zip(coeff(W[i]),coeff(W[j])))
def dominant(i,j):
 a,b,c=diff(i,j)
 return a>=0 and c>=0 and (b>=0 or (a>0 and b*b<=4*a*c))
def bracket(i,j):
 # These two actual pairs have exactly one positive root.
 a,b,c=diff(i,j);assert a>0 and c<0
 def p(r):
  s=(2/r)**3;return (a*s+b)*s+c
 # unique positive s root, decreasing s with rs, bracket rs at rational grid
 lo=Q(1);hi=Q(4);assert p(lo)>0>p(hi)
 for _ in range(32):
  m=(lo+hi)/2
  if p(m)>0:lo=m
  else:hi=m
 # concise decimal brackets outward 1e-6
 d=10**6;rl=Q((lo*d).__floor__(),d);rh=Q((hi*d).__ceil__(),d)
 assert p(rl)>0>p(rh)
 return dict(pair=[i,j],coeff=list(map(str,(a,b,c))),rs_bracket=list(map(str,(rl,rh))),p_lo=str(p(rl)),p_hi=str(p(rh)))
def value(i,rs):
 s=(2/rs)**3;a,b,c=coeff(W[i]);return (a*s*s+b*s+c)/s
dom=[(i,j)for i in W for j in W if i!=j and dominant(i,j)]
assert ('credited_cross','prior_own')in dom and ('matched_norm','credited_cross')in dom
assert diff('matched_norm','credited_cross')==(Q(0),Q(0),Q('0.00000674'))
rows=[]
for rs in map(Q,['1','1.2','1.6','1.8','2','2.096','2.097','2.098','2.2','2.4','3','4']):
 vals={i:value(i,rs)for i in W}
 strict=max(vals[i]for i in W if W[i]['qualified']);proposal=max(vals.values())
 rows.append(dict(rs=str(rs),values={i:str(v)for i,v in vals.items()},qualified_winner=[i for i,v in vals.items()if v==strict and W[i]['qualified']],candidate_winner=[i for i,v in vals.items()if v==proposal],qualified_floor=str(strict),candidate_floor=str(proposal)))
out=dict(dominated_pairs=dom,crossover=[bracket('retuned_norm','credited_cross'),bracket('retuned_norm','matched_norm')],rows=rows)
print(json.dumps(out,separators=(',',':')))
