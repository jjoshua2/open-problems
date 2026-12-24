"""Exact affine transfer of all three new t-J witnesses; no local PSD rerun."""
from fractions import Fraction as F
from pathlib import Path
import csv
# Each method is (orientations, local c, global chemical-potential sum, bond divisor).
lines={
 "pair_3x3":(1,F(-322520,100000),F(4*-110039+4*-74791-296976,100000),6),
 "triple_3x3":(1,F(-322440,100000),F(4*-108393+4*-68908-317379,100000),6),
 "cut10":(8,F(-334950,100000),F(16*sum([-86990,-137452,-47279,-58518,-269044]),100000),52),
}
rows=[
 ("tJ/square_18_P_h2_J0.4",18,8,8,"3,3;3,-3",F(-198851,270000),"-0.65904","ED calibration"),
 ("tJ/square_26_P_h2_J0.4",26,12,12,"5,1;-1,5",F(-264673,390000),"-0.57978","ED calibration"),
 ("tJ/square_26_P_h4_J0.4",26,11,11,"5,1;-1,5",F(-210283,260000),"-0.68946","ED calibration"),
 ("tJ/square_64_P_h8_J0.4",64,28,28,"8,0;0,8",F(-121597,160000),"-0.663366742665625","variational reference"),
]
def calc():
 out=[]
 for name,n,u,d,per,old,hi,role in rows:
  delta=F(n-u-d,n)
  score={k:(m*c+mu*delta)/W for k,(m,c,mu,W) in lines.items()}
  best=max(score,key=score.get);lo=score[best]
  assert lo>old and lo<F(hi)
  out.append(dict(instance=name,n_sites=n,N_up=u,N_dn=d,hole_fraction=str(delta),period_vectors=per,old_lower_site=str(old),**{k:str(x) for k,x in score.items()},best=best,lower_site=str(lo),lower_site_decimal=float(lo),lower_total=str(lo*n),gain_site=str(lo-old),listed_variational_site=hi,role=role))
 return out
if __name__=='__main__':
 out=calc();path=Path(__file__).parent/'transfer.csv'
 with path.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
 print(len(out), "exact transfer rows")

