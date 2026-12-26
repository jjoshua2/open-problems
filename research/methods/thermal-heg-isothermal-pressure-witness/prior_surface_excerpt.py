
#!/usr/bin/env python3
"""Exact-rational conditional thermodynamic free-energy surface, 0<rs<=4, 0<=T/TF<=1.
No interpolation of finite-cell results. See THERMAL_TRANSFER.md and source proofs.
"""
from fractions import Fraction as Q
from pathlib import Path
import re,json
D=Path(__file__).resolve().parent
# Physically scaled independent floors, converted to common reference g²Fphys.
anchors={Q(0):Q('-.530661869'),Q('.5'):Q('-2.633437')/4,Q(1):Q('-.821513'),Q(2):Q('-.297648')*4}
# Outward upper coefficient ceilings from independent exact reference trial replay.
K=Q('.763143205828');S=Q('-1.266480344354');C=Q('-.191065489890')
Ksea=Q('.276238');Csea=Q('-.2290825')
Ki=Q('.781172130520');Si=Q('-1.311833991865');Ci=Q('-.086924699237')
# Conditional on exact independently checked rs1 thermodynamic ground anchor 10023/20000.
def L0(g):
 if g<=Q('.5'):return (1-2*g)*Q('.27623764')+2*g*Q('.1252875')
 return Q('.3502875')-Q('.45')*g
def L1(g):
 a,b=(Q(0),Q('.5')) if g<=Q('.5') else ((Q('.5'),Q(1)) if g<=1 else (Q(1),Q(2)));u=(g-a)/(b-a)
 return anchors[a]*(1-u)+anchors[b]*u

def bounds(rs,tau):
 g=Q(rs)/2;t=Q(tau);assert 0<g<=2 and 0<=t<=1
 if t==0:low=L0(g)
 elif t==1:low=L1(g)
 else:
  l=max(Q(0),(g-2*(1-t))/t);u=min(Q(2),g/t);assert l<=u
  # Top breakpoints .5,1, and bottom breakpoint .5 mapped to gt.
  opts=[l,u]+[x for x in (Q('.5'),Q(1),(g-Q('.5')*(1-t))/t) if l<=x<=u]
  vals=[]
  for gt in opts:
   gb=(g-t*gt)/(1-t);assert 0<=gb<=2 and t*gt+(1-t)*gb==g
   v=(1-t)*L0(gb)+t*L1(gt)
   vals.append(v)
  low=max(vals)
  assert low>=(1-t)*L0(g)+t*L1(g)
 hi=min(K+t*S+g*C,Ksea+g*Csea,Ki+t*Si+g*Ci)
 if g==Q('.5'):hi=min(hi,Q('.61619')/4) # independently certified credited rs1 ground upper; valid also for T>0
 low/=g*g;hi/=g*g;assert low<=hi
 return low,hi

def interval(log,prefix):
 rows=[line for line in log.splitlines() if line.startswith(prefix)]
 assert len(rows)==1,(prefix,len(rows));out=re.findall(r'\[([+\-\d.eE]+), ([+\-\d.eE]+)\]',rows[0]);assert out
 return [(Q(a),Q(b)) for a,b in out]

def verify():
 upper=(D/'upper_temperature.log').read_text()
 pairs=interval(upper,'reference kinetic entropy coulomb');assert len(pairs)==3
 for (a,b),x in zip(pairs,(K,S,C)):assert a<=b<=x
 # exact log parser rejects prior shadow-bug results, failed logs, or a crossing with rigorous upper.
 baselines=(D/'ideal_baseline.log').read_text()
 pairs=interval(baselines,'ideal Gibbs reference kinetic entropy coulomb');assert len(pairs)==3
 for (a,b),x in zip(pairs,(Ki,Si,Ci)):assert a<=b<=x
 assert Q('-.530661869')<=interval(baselines,'reference ideal f0')[0][0]
 a,b=interval(baselines,'Fermi sea reference kinetic and exchange')[0];assert Q('.27623764')<=a<=b<=Ksea
 for rs,g,stem in [(1,Q('.5'),'lower_rs1'),(4,Q(2),'lower_rs4')]:
  lo,hi=interval((D/(stem+'.log')).read_text(),'strict directed lower interval')[0]
  actual=anchors[g]/(g*g);up=bounds(rs,1)[1]
  assert actual<=lo<=hi<=up
  baseline_line=[line for line in baselines.splitlines() if line.startswith('g ['+str(float(g))+',') and 'elementary lower interval' in line]
  assert len(baseline_line)==1
  raw=re.findall(r'\[([+\-\d.eE]+), ([+\-\d.eE]+)\]',baseline_line[0]);b=Q(raw[-1][1]);assert actual>b
  ideal_line=[line for line in baselines.splitlines() if line.startswith('g ['+str(float(g))+',') and 'ideal Gibbs variational upper interval' in line]
  assert len(ideal_line)==1
  raw=re.findall(r'\[([+\-\d.eE]+), ([+\-\d.eE]+)\]',ideal_line[0]);assert up<Q(raw[-1][0])
  print('verified endpoint',rs,'floor',str(actual),'upper',str(up),'baseline lower gain at least',float(actual-b))
 # Fine sample grid is only sanity check; theorem proves whole continuous domain.
 for x in range(101):
  rs=Q(4*(x+1),101)
  for j in range(101):bounds(rs,Q(j,100))
 print('all 10201 exact rational sample enclosures ordered; analytic proof applies continuously')

if __name__=='__main__':
 verify()
 for rs in (Q(1,10),Q(1,2),1,Q('1.5'),2,3,4):
  for t in (0,Q('.25'),Q('.5'),Q('.75'),1):
   l,u=bounds(rs,t);print(json.dumps({'rs':str(rs),'tau':str(t),'lower':str(l),'upper':str(u),'decimal':[float(l),float(u)]}))
