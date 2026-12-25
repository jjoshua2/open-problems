from fractions import Fraction as F
from math import comb
import csv,json
L={int(a[0].split('_')[-1]):F(a[1]) for a in csv.reader(open('new-verified-anchors.csv'))}
OLD={1:F('-2541499086547/4800000000000'),2:F('-1603097/4800000')}
U={2:F('-145573223/500000000'),4:F('-4003314469/25000000000')}
def m2(i):return max(F(1,64),(1+4*(1-2*i))/64,8*(1-2*i)/64,1-8*i)
def wall(i):return max(0,1-8*i)
def capN(E):return max(0,-E/4)
rows=[]
for v,u in U.items():
 k=v//2;g=v-k; l=L[k];prev=OLD[k];i=(u-l)/g;assert l>prev
 p={'V':v,'lower_at':k,'lower':str(l),'upper':str(u),'i_upper':str(i),'ground_M2':str(m2(i)),'old_L_new_U_M2':str(m2((u-prev)/g)),'ground_neg':str(capN(u))}
 cutoff=(F(g,2)-u+l)/F(7,10) # strict >1/64 iff c>0, if path bound positive stronger
 p['GC_nontrivial_cutoff_strict']=str(cutoff)
 p['GC_M2']={str(T):str(m2((u+F(7,10)*T-l)/g)) for T in [F(1,10),F(1,5),F(3,10),F(39,100),F(2,5),F(1,2),F(1),F(122,100),F(123,100)]}
 ncut=-u/F(658,1000);p['canonical_neg_positive_cutoff_strict']=str(ncut)
 p['canonical_neg']={str(T):str(capN(u+F(658,1000)*T)) for T in ([F(2,5),F(44,100),F(45,100)] if v==2 else [F(24,100),F(243,1000),F(244,1000)])}
 if v==4:
  wcut=(F(g,8)-u+l)/F(658,1000)
  p['canonical_wall_positive_cutoff_strict']=str(wcut)
  p['canonical_wall_M2_and_prob']={str(T):str(wall((u+F(658,1000)*T-l)/g)) for T in [F(0),F(1,10),F(11,100),F(15,100),F(158,1000),F(159,1000)]}
 # verify exact monotone gains against previous anchor at ground and thermal grid incl nonwins
 assert m2(i)>m2((u-prev)/g) and cutoff>0 and ncut>0
 for t,s in p['GC_M2'].items():assert F(s)>=m2((u+F(7,10)*F(t)-prev)/g)
 rows.append(p);print('V',v,json.dumps(p));print('ground_M2',float(F(p['ground_M2'])),'GC cutoff',float(cutoff),'neg cutoff',float(ncut));print('GC',[(x,float(F(y)))for x,y in p['GC_M2'].items()]);print('neg',[(x,float(F(y)))for x,y in p['canonical_neg'].items()])
 if v==4:print('wall cutoff',float(wcut),'wall',[(x,float(F(y)))for x,y in p['canonical_wall_M2_and_prob'].items()])
open('combined-rows.json','w').write(json.dumps(rows,indent=2)+'\n')
