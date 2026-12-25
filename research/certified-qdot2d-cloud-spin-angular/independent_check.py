import json,sys
from fractions import Fraction as F
from itertools import product,combinations
from math import isqrt
A=json.loads(sys.argv[1]);R=json.loads(sys.argv[2])
# circular oscillator levels explicitly enumerate n+,n-, sort by shell then angular labels
orb=sorted((1+p+m,p-m)for p,m in product(range(70),repeat=2))
def bottom(n):
 if not n:return 0,{0}
 E=sum(e for e,m in orb[:n]);last=orb[n-1][0];filled=[m for e,m in orb if e<last];shell=[m for e,m in orb if e==last];k=n-len(filled)
 return E,{sum(filled)+sum(x)for x in combinations(shell,k)}
def sqrtfloor(x,D=10**12):
 return F(isqrt((x*D*D).numerator//(x*D*D).denominator),D)
def floor(x,D=1):return F((x*D).numerator//(x*D).denominator,D)
def ceil(x,D=1):return -floor(-x,D)
src={x['id']:x for x in A['sources']}
rows={r['id']:r for r in R['rows']}
budgets={}
for d in A['targets']:
 N,a,b=d['n'],d['a'],d['b'];w,L,U=map(F,[d['w'],d['l'],d['u']]);l,u=L/w,U/w
 p=N*(N-1)//2;Arel=bottom(a)[0]+bottom(b)[0]-1
 B=F(p**3,N)/w
 # independent equivalent polynomial infeasibility; y>=A positive.
 def fail(y):
  return 3*y*y-2*(l-1)*y-Arel*Arel<0 or (y*y-Arel*Arel)**2<B*y
 ylo=max(F(Arel),2*(l-1)/3);yhi=u-1
 lo0,hi0=2*(l-1)/3,u-1
 # monotone exact lower via interval subdivision; keep safe lower, whether equality supported or not.
 x,z=ylo,yhi;assert not fail(z)
 for k in range(60):
  m=(x+z)/2
  if fail(m):x=m
  else:z=m
 ylo=max(ylo,x)
 # independent verify upper fixed point outcome; exact integer sqrt, max 100 steps.
 for _ in range(100):
  ynew=u-1-sqrtfloor(B/yhi)/2
  if ynew>=yhi:break
  yhi=ynew
 locallocal=(ylo,yhi)
 # direct algebra check upper root: g(y)=4y(u-1-y)^2 decreasing at y>(u-1)/3.
 assert yhi>= (u-1)/3 and 4*yhi*(u-1-yhi)**2<=B
 # check selected exact dilation mesh constraints with physical I, not author's Z formula.
 bestlo,besthi=ylo,yhi;wl=wh=None
 for q in A['auxiliary']:
  if q['id'].rsplit('_w',1)[0]!=d['id'].rsplit('_w',1)[0]:continue
  wp=F(q['id'].rsplit('_w',1)[1]);lp=F(q['l'])
  assert wp>=F(str(src[q['id']]['params']['omega']))
  for i in range(5,1201):
   s=F(i,200)
   # T coefficient with virial T=(3/2)w²I-E, Coulomb=2(E-w²I)
   cE=-(1/s)**2+2/s
   cI=(3*w*w*F(1,2)/s**2)-(2*w*w/s)+wp*wp*s*s/2
   if not cI:continue
   # external frequency trial upper given E interval
   e=U if cE>=0 else L
   moment=(lp-cE*e)/cI
   y=w*moment-1
   if cI>0 and y>bestlo:bestlo=y;wl=(q['id'],str(s),str(y))
   if cI<0 and y<besthi:besthi=y;wh=(q['id'],str(s),str(y))
 ylo,yhi=bestlo,besthi;assert ylo<=yhi
 clo=max(sqrtfloor(B/yhi),2*(l-1-yhi));chi=min(2*(u-1-ylo),yhi-F(Arel*Arel)/yhi)
 assert 0<clo<=chi
 Bosc=min(u-clo,2*yhi+2-l)
 shell0=bottom(a)[0]+bottom(b)[0]
 allM={x+y for x in bottom(a)[1]for y in bottom(b)[1]}
 # SU2 highest weight populations; exact independently computed shell floor.
 S2=[k for k in range(abs(a-b),N+1,2)if bottom((N+k)//2)[0]+bottom((N-k)//2)[0]<=Bosc]
 assert S2
 integer_budget=int(floor(Bosc))-N;Mmax=integer_budget
 specific=None
 if floor(Bosc)==shell0:
  Mmax=max(abs(x)for x in allM)
  # all remaining minimal-shell labels equally absolute -> exact Lz²
  if len({abs(x)for x in allM})==1:specific=abs(next(iter(allM)))
 r=rows[d['id']]
 out={"E":[L,U],"radius2":[(1+ylo)/(N*w),(1+yhi)/(N*w)],"pairdist2":[N*ylo/(p*w),N*yhi/(p*w)],"C":[clo*w,chi*w],"C_fraction":[clo/u,chi/l],"oscillator_bottom_weight_min":max(F(0),1-(Bosc-shell0)),"dimensionless_width_prior":hi0-lo0,"local_width":locallocal[1]-locallocal[0],"final_width":yhi-ylo}
 for key,v in out.items():
  if isinstance(v,list):assert v==list(map(F,r[key]))
  else:assert v==F(r[key])
 assert r["transfer_lo"]== (list(wl)if wl else None) and r["transfer_hi"]==(list(wh)if wh else None)
 assert r["spin2_max"]==max(S2) and r["Lz_abs_max"]==Mmax and r["oscillator_quanta_max"]==integer_budget
 if r["Lz_abs_exact"] is not None:assert r["Lz_abs_exact"]==specific
 # preserve only actual proven exact labels; if additional same shell candidate, don't register here.
 for k in ["radius2","pairdist2","C","C_fraction"]:
  assert [floor(out[k][0],10**10),ceil(out[k][1],10**10)]==list(map(F,r[k+"_outward10"]))
 assert floor(out["oscillator_bottom_weight_min"],10**10)==F(r["oscillator_bottom_weight_outward10"])
 assert floor(1-out["final_width"]/out["local_width"],10**10)==F(r["transfer_relative_width_gain_outward10"])
 assert floor(1-out["final_width"]/out["dimensionless_width_prior"],10**10)==F(r["simple_virial_relative_width_gain_outward10"])
 budgets[d['id']]={"oscillator_quanta_expectation_upper":str(Bosc-N),"integer_angular_energy_budget":integer_budget,"minimal_shell_Lz":sorted(allM)if floor(Bosc)==shell0 else None}
 print(d["id"],"exact row match",max(S2),Mmax,r["Lz_abs_exact"],"bottom weight",float(out['oscillator_bottom_weight_min']))
for z in R['large_size_comparison']:
 w=z['w'];a=rows['QDot2D/harmonic_40_O_20_20_w'+w];b=rows['QDot2D/harmonic_60_O_30_30_w'+w]
 gap=F(b['radius2'][0])-F(a['radius2'][1]);assert gap>0
 assert floor(gap,10**10)==F(z['radius2_gap_min']) and floor(F(b['radius2'][0])/F(a['radius2'][1]),10**10)==F(z['ratio_of_rms_radii_min_squared'])
print("BUDGETS",json.dumps(budgets,separators=(",",":")))
print("PASS all20 independent physical root/mesh/oscillator rows, all three size comparisons")
