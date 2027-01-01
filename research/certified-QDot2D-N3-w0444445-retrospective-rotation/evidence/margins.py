from fractions import Fraction as F
from decimal import Decimal, localcontext
from pathlib import Path
import json,hashlib
p=next(Path('sources').glob('*official-source.json'));raw=p.read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='26458c49d65b292ee3d36161c95946705406d585'
s=json.loads(raw,parse_float=F);assert s['instance_id']=='QDot2D/harmonic_3_O_2_1_w0.444445' and s['params']=={'omega':F(88889,200000),'N_up':2,'N_dn':1}
w=s['params']['omega'];u=F('3.244759102854653');L0=F('3.293139641518073');L2=F('3.316706477864242');other1=F('3.494123018517573');high=F('3.582807502320342');com=F('3.563955738');quartet=F('3.351785174262842')
# All angular magnitudes, all COM sectors: separately classify m=0,1,2, 3..5,
# and m>=6 using the lower free oscillator slope omega (Coulomb positive).
# Exclude the already-known ground partner levels from this table.
def margins(a,opposite):
 # for competitor of magnitude m, H_Omega>= floor-a*m; candidate <= u-a (ground) or u+a (opposite).
 shift=1 if opposite else -1
 d={f'COM0 m={m}':f-u-a*(m+shift) for m,f in [(0,L0),(1,other1),(2,L2),(3,high),(4,high),(5,high)]}
 d.update({f'COMexc m={m}':com-u-a*(m+shift) for m in range(6)})
 d['m>=6 all COM (minimum at m=6)']=9*w-u-a*(6+shift)
 # m=0 ground margin improves with a, so worst on [0,a] is at 0 not a.
 if not opposite:
  d['COM0 m=0 uniform']=L0-u;d['COMexc m=0 uniform']=com-u
 assert w>a
 return d
G=F('0.07');X=F('0.02');mg=margins(G,False);mx=margins(X,True);assert all(v>0 for v in mg.values()) and all(v>0 for v in mx.values())
# Exact stronger open certified ranges, limited by L=2 competitor.
Gc=L2-u;Xc=(L2-u)/3
for a,opp in [(Gc,False),(Xc,True)]:
 d=margins(a,opp);assert d['COM0 m=2']==0 and all(v>0 for k,v in d.items() if k!='COM0 m=2')
# At Omega=0 distinct excitation floor min over all competing levels; spin cases included by SU2 fixed M.
zero_gap=min(margins(F(0),False).values());assert zero_gap==L0-u
with localcontext() as c:
 c.prec=60
 def p(x):return {'fraction':str(x),'decimal':str(Decimal(x.numerator)/Decimal(x.denominator))}
 out={'omega':p(w),'U_ground':p(u),'floors':{k:p(v) for k,v in {'L0':L0,'L2':L2,'other_absL1':other1,'COM0_absLge3':high,'COM_excited':com,'quartet_at_zero':quartet}.items()},'margin_ground_closed_0_07':{k:p(v) for k,v in mg.items()},'margin_first_opposite_closed_0_02':{k:p(v) for k,v in mx.items()},'stronger_strict_open_ground_cap':p(Gc),'stronger_strict_open_opposite_cap':p(Xc),'at_stronger_ground_cap':{k:p(v) for k,v in margins(Gc,False).items()},'at_stronger_opposite_cap':{k:p(v) for k,v in margins(Xc,True).items()},'at_zero_gap_distinct_lower':p(zero_gap)}
print(json.dumps(out,indent=2))
