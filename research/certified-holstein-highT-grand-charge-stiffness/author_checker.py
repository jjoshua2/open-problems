from fractions import Fraction as F
q=F(81,100); Lmin=40; R=1
# Prior exact neutral count checker 65b5d5c95cf9c3857fd87393a6d2b45134fbb0bc.
rows=[
('spinless chain',2,F(13,4),F(5,4),F(133271,10**6),F(1)),
('spinful chain',2,F(9,2),F(5,4),F(150541,10**6),F(283,200)),
('square',4,F(17,2),F(7,6),F(97385,10**6),F(283,200)),
('cubic',6,F(12),F(10,9),F(75981,10**6),F(283,200)),
]
for name,z,T,r,neutral,hopnorm in rows:
 p=z*r*hopnorm/T
 # exp(1/L)<=1/(1-1/L)<=40/39, exact for L>=40
 assert p*F(40,39)<q
 winding_add=2*q**Lmin/(r*(1-q))
 gap=1-1/r-neutral-winding_add
 assert gap>0
 print(name,'p=',p,'p*40/39=',float(p*F(40,39)),
       'winding add=',float(winding_add),'remaining deletion margin=',float(gap))
 # Negative control: no winding length exclusion produces much larger cap.
 assert neutral+2/(r*(1-q))>1-1/r
# F'' per site <=4T q^L/(1-q), stiffness <=4T L^2 q^L/(1-q).
# pair phase theta_pair=2 theta electron -> derivative divided by4.
assert F(4,1)/(1-q)==F(400,19)
print('all exact checks pass')
