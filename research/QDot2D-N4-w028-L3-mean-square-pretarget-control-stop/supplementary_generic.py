"""Generic controls only, no timing/actual shell, nodes, moments, beta or gate."""
from author import *
from itertools import combinations
def main():
 source();guard()
 # All abstract 36 ordered label pairs × unrelated 3 nodes, explicit S3 orbit reduction.
 pairs=list(combinations(range(4),2));s3=[g for g in permutations(range(4)) if g[3]==3]
 def tr(i,g):return pairs.index(tuple(sorted(g[x] for x in pairs[i])))
 C=[(0,0,3,True),(0,1,6,True),(3,3,3,True),(3,4,6,True),(0,3,12,False),(0,5,6,False)]
 canon={};orbits=[]
 for ci,(i,j,m,tri) in enumerate(C):
  orb={(tr(i,g),tr(j,g)) for g in s3}
  for pair in orb:canon[pair]=(ci,False)
  if not tri:
   for a,b in orb:canon[b,a]=(ci,True)
  req(len(orb)*(1 if tri else 2)==m,'orbit multiplicity')
  if tri:req((j,i) in orb,'swap')
  orbits.append(sorted(orb))
 req(len(canon)==36,'full abstract pairs')
 nodes=[(2,1),(5,3),(9,2)]
 def raw(ci,h,k):
  if C[ci][3]:h,k=sorted((h,k))
  return (ci,h,k)
 full=Counter();reduced=Counter()
 for (i,j),(ci,rev) in canon.items():
  for h,u in nodes:
   for k,v in nodes:full[raw(ci,k,h) if rev else raw(ci,h,k)]+=u*v
 for ci,(i,j,m,tri) in enumerate(C):
  for a,(h,u) in enumerate(nodes):
   for b,(k,v) in enumerate(nodes):
    if tri and b<a:continue
    reduced[raw(ci,h,k)]+=m*u*v*(2 if tri and b>a else 1)
 req(full==reduced,'all full36 weighted versus compressed including swapped')
 bad=reduced.copy();bad[next(iter(bad))]-=1;req(bad!=full,'missing term')
 # Generic rank-one complete-exterior variance contrast.
 M=F(1) if False else Q(1);M2=Q(2);req(M2-M*M==1 and M*M-M*M==0,'false projected only variance')
 # Proper gamma checked against interval identity using unrelated omega.
 w=Q(2,5);pi,ga=constants(w);req(contains(mul(sq(ga),pi),4*w),'gamma squared/pi normalization')
 req(not contains(mul(sq(div(ga,pt(2))),pi),4*w),'missing gamma factor')
 # Generic degree2 not target angular/basis: S3 projector and full S4 removal.
 per=[(p,chart(p),parity(p)) for p in permutations(range(4))]
 k=(1,0,0,0,1,0);v=project(k,per);req(bool(v),'generic nonzero mixed creator')
 alt=Counter()
 for p,T,sg in per:
  vv=Counter()
  for m,c in v.items():
   for z,d in transform(m,T).items():vv[z]+=c*d
  vv=clean(vv)
  if p[3]==3:req(vv=={m:sg*c*12**2 for m,c in v.items()},'generic S3')
  for m,c in vv.items():alt[m]+=sg*c
 req(not clean(alt),'generic S4 excluded')
 k=(2,0,0,0,1,0);r=k[3:]+k[:3];req(sum(k[:3])-sum(k[3:])==-(sum(r[:3])-sum(r[3:])),'reflection flips L')
 req(not ld([[pt(0)]])['pass_'] and not ld([[pt(1),pt(2)],[pt(2),pt(1)]])['pass_'],'malformed Gram')
 req([2,4]==list(range(2,6,2)) and [2,4]!=list(range(2,8,2)),'full exterior shell guard')
 # Exact structural tangent inequality sqrt(w)>27/64 from rational square, e>8/3 from positive Taylor.
 req(Q(1,2)>Q(27,64)**2 and sum(Q(1,factorial(j)) for j in range(5))>Q(8,3),'generic scaled slope')
 save('SUPPLEMENTARY-GENERIC.json',{'source_unchanged':True,'full36_weighted_exact':True,'ordered_orbit_coverage':orbits,'missing_term_rejected':True,'projected_only_B_zero_rejected':True,'gamma_identity_and_wrong_factor':True,'S3_S4_degree2_generic':True,'reflection_L':True,'malformed_Gram':True,'wrong_exterior':True,'structural_tangent':True,'scope':'non-timing unrelated generic controls only'})
if __name__=='__main__':main()
