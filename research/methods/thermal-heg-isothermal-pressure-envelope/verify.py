from fractions import Fraction as Q
import json
# All four anchors at same rs2 and absolute T, independently qualified.
W={
 "prior_own":dict(L=Q('-.820293'),mu=Q('.1442485'),R=Q('1.393858'),qualified=True),
 "credited_cross":dict(L=Q('-.81824055'),mu=Q('.1442485'),R=Q('1.393858'),qualified=True),
 "matched_norm":dict(L=Q('-.81823381'),mu=Q('.1442485'),R=Q('1.393858'),qualified=True),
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
prior_rows=json.loads("[{\"rs\":\"1\",\"theta\":\"1/4\",\"new\":\"-111418809260260402019536122763/124131537280000000000000000000\",\"credit\":\"-103308298341726513821/111508640000000000000\",\"basic\":\"-8625401/125000000\",\"old_surface\":\"-1129987/4000000\",\"updated_surface\":\"-1129987/4000000\",\"upper\":\"646787/1000000\",\"strongest\":\"-8625401/125000000\",\"new_vs_credit\":true,\"new_vs_basic\":false,\"new_vs_updated\":false},{\"rs\":\"6/5\",\"theta\":\"9/25\",\"new\":\"-770896111214510379632900160277/1090999839375000000000000000000\",\"credit\":\"-708278275506970158359/980056406250000000000\",\"basic\":\"-361500473/1000000000\",\"old_surface\":\"-2368201/4500000\",\"updated_surface\":\"-94317847/180000000\",\"upper\":\"277577/720000\",\"strongest\":\"-361500473/1000000000\",\"new_vs_credit\":true,\"new_vs_basic\":false,\"new_vs_updated\":false},{\"rs\":\"8/5\",\"theta\":\"16/25\",\"new\":\"-571878920162333161206705773259403/868920760960000000000000000000000\",\"credit\":\"-73997765057968509029243/111508640000000000000000\",\"basic\":\"-728372787/1000000000\",\"old_surface\":\"-47413867/64000000\",\"updated_surface\":\"-58959689/80000000\",\"upper\":\"-1251603790441/4000000000000\",\"strongest\":\"-571878920162333161206705773259403/868920760960000000000000000000000\",\"new_vs_credit\":true,\"new_vs_basic\":true,\"new_vs_updated\":true},{\"rs\":\"9/5\",\"theta\":\"81/100\",\"new\":\"-18952549171389603888925457264655871/26393468114160000000000000000000000\",\"credit\":\"-2441703707744715174208751/3387074940000000000000000\",\"basic\":\"-863411387/1000000000\",\"old_surface\":\"-255995747/324000000\",\"updated_surface\":\"-1273415647/1620000000\",\"upper\":\"-21733240699987/40500000000000\",\"strongest\":\"-18952549171389603888925457264655871/26393468114160000000000000000000000\",\"new_vs_credit\":true,\"new_vs_basic\":true,\"new_vs_updated\":true},{\"rs\":\"2\",\"theta\":\"1\",\"new\":\"-81741107/100000000\",\"credit\":\"-16364811/20000000\",\"basic\":\"-981381387/1000000000\",\"old_surface\":\"-821513/1000000\",\"updated_surface\":\"-81741107/100000000\",\"upper\":\"-10850041069/15625000000\",\"strongest\":\"-81741107/100000000\",\"new_vs_credit\":true,\"new_vs_basic\":true,\"new_vs_updated\":false},{\"rs\":\"11/5\",\"theta\":\"121/100\",\"new\":\"-137762386413361942100094067731650773/144566691604720000000000000000000000\",\"credit\":\"-17663752216980163097234213/18552249980000000000000000\",\"basic\":\"-1087206201/1000000000\",\"old_surface\":null,\"updated_surface\":null,\"upper\":\"-48973502485967/60500000000000\",\"strongest\":\"-17663752216980163097234213/18552249980000000000000000\",\"new_vs_credit\":false,\"new_vs_basic\":true,\"new_vs_updated\":null},{\"rs\":\"12/5\",\"theta\":\"36/25\",\"new\":\"-156987217312277019552339124733023/139647979440000000000000000000000\",\"credit\":\"-140729708067194557675241/125447220000000000000000\",\"basic\":\"-591905147/500000000\",\"old_surface\":null,\"updated_surface\":null,\"upper\":\"-1007708654617/1125000000000\",\"strongest\":\"-140729708067194557675241/125447220000000000000000\",\"new_vs_credit\":false,\"new_vs_basic\":true,\"new_vs_updated\":null},{\"rs\":\"3\",\"theta\":\"9/4\",\"new\":\"-2916205340317216851525099839723/1564057369728000000000000000000\",\"credit\":\"-372830371925500779163/200715552000000000000\",\"basic\":\"-358576779/250000000\",\"old_surface\":null,\"updated_surface\":null,\"upper\":\"-4746071607607/4500000000000\",\"strongest\":\"-358576779/250000000\",\"new_vs_credit\":false,\"new_vs_basic\":false,\"new_vs_updated\":null},{\"rs\":\"4\",\"theta\":\"4\",\"new\":\"-494849335940544497660463877237/124131537280000000000000000000\",\"credit\":\"-442544284009878486179/111508640000000000000\",\"basic\":\"-1767226731/1000000000\",\"old_surface\":null,\"updated_surface\":null,\"upper\":\"-585613643921/500000000000\",\"strongest\":\"-1767226731/1000000000\",\"new_vs_credit\":false,\"new_vs_basic\":false,\"new_vs_updated\":null}]");peer_rows=json.loads("[{\"rs\":\"1\",\"original_basic\":\"-8625401/125000000\",\"stronger_direct_log\":\"-2139957/31250000\",\"new_vs_basic\":false,\"corrected_strongest\":\"-2139957/31250000\",\"winner\":[\"direct_log\"]},{\"rs\":\"6/5\",\"original_basic\":\"-361500473/1000000000\",\"stronger_direct_log\":\"-361033327/1000000000\",\"new_vs_basic\":false,\"corrected_strongest\":\"-361033327/1000000000\",\"winner\":[\"direct_log\"]},{\"rs\":\"8/5\",\"original_basic\":\"-728372787/1000000000\",\"stronger_direct_log\":\"-363980637/500000000\",\"new_vs_basic\":true,\"corrected_strongest\":\"-571878920162333161206705773259403/868920760960000000000000000000000\",\"winner\":[\"new\"]},{\"rs\":\"9/5\",\"original_basic\":\"-863411387/1000000000\",\"stronger_direct_log\":\"-53938353/62500000\",\"new_vs_basic\":true,\"corrected_strongest\":\"-18952549171389603888925457264655871/26393468114160000000000000000000000\",\"winner\":[\"new\"]},{\"rs\":\"2\",\"original_basic\":\"-981381387/1000000000\",\"stronger_direct_log\":\"-980992857/1000000000\",\"new_vs_basic\":true,\"corrected_strongest\":\"-81741107/100000000\",\"winner\":[\"new\",\"updated_surface\"]},{\"rs\":\"11/5\",\"original_basic\":\"-1087206201/1000000000\",\"stronger_direct_log\":\"-135853003/125000000\",\"new_vs_basic\":true,\"corrected_strongest\":\"-17663752216980163097234213/18552249980000000000000000\",\"winner\":[\"credit\"]},{\"rs\":\"12/5\",\"original_basic\":\"-591905147/500000000\",\"stronger_direct_log\":\"-9467461/8000000\",\"new_vs_basic\":true,\"corrected_strongest\":\"-140729708067194557675241/125447220000000000000000\",\"winner\":[\"credit\"]},{\"rs\":\"3\",\"original_basic\":\"-358576779/250000000\",\"stronger_direct_log\":\"-1433937003/1000000000\",\"new_vs_basic\":false,\"corrected_strongest\":\"-1433937003/1000000000\",\"winner\":[\"direct_log\"]},{\"rs\":\"4\",\"original_basic\":\"-1767226731/1000000000\",\"stronger_direct_log\":\"-883430659/500000000\",\"new_vs_basic\":false,\"corrected_strongest\":\"-883430659/500000000\",\"winner\":[\"direct_log\"]}]")
combined=[]
for t,x in zip(prior_rows,peer_rows):
 assert t['rs']==x['rs']
 cand=next(z for z in rows if z['rs']==t['rs'])
 old=Q(x['corrected_strongest']);v=Q(cand['qualified_floor']);selected=max(old,v)
 combined.append(dict(rs=t['rs'],previous_corrected=str(old),four_pressure=str(v),new_strongest=str(selected),improved=selected>old))
assert sum(x['improved'] for x in combined)==2
out=dict(overall_corrected=combined,dominated_pairs=dom,crossover=[bracket('retuned_norm','credited_cross'),bracket('retuned_norm','matched_norm')],rows=rows)
print(json.dumps(out,separators=(',',':')))
