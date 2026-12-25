
from fractions import Fraction as F
a=F(-198703,250000);b=F(-12189,25000);U80=F(4,5)*a+F(1,5)*b;U875=(a+b)/2
assert U80==F(-458351,625000) and U875==F(-320593,500000) 
for L in [120,240,360]:
 for frac,n in [(F(4,5),F(4,5)),(F(1,2),F(7,8))]:
  w=int(L*frac);u=L-w;assert F(w,L)==frac and w%6==0 and L%4==0 and u%2==0 and L%2==0
  A=w*L;B=u*L;q1=F(3,8)*A;q2=F(1,2)*B
  assert q1.denominator==q2.denominator==1 and 2*(q1+q2)==n*L*L
  print("REGION counts",L,w,u,"density",n,"N_up=N_down",q1+q2,"boundary",2*L)
print("CHORDS",U80,float(U80),U875,float(U875))
