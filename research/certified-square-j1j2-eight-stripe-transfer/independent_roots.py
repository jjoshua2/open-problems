from fractions import Fraction as F
from pathlib import Path
import json
P=json.loads(Path("parts.json").read_text());A=F(P["1"]);B=F(P["2"])
assert A+F(2,5)*B==F(-68146144509619654956211387073418071,134905616589844125847490031682156160)
L={F('.52'):F(-251459523,500000000),F('.55'):F(-499018278541,10**12),F('.65'):F(-102231992549,200000000000)}
E=[F('-3.651094'),F('-3.128420'),F('-1.801939'),F(0),F(2)]
for r in json.loads(Path("rows.json").read_text()):
 j=F(r["instance"].split("_")[-1]);k=F(r["anchor"]);c=F(r["slope"]);alpha=j/k;d=1-alpha
 assert 0<alpha<1 and d>0 and c>0
 U=A+j*B;assert U==F(r["U"]) and L[k]==F(r["L"])
 b=min((x-c*s)/8 for s,x in enumerate(E));assert b==F(r["intercept"])
 a=(U-alpha*L[k]-d*(b+min(E)/8))/(d*c);assert a==F(r["a"])
 v=F(r["v"]);w=v-F(1,10**9)
 C=F(3,4)*(1+2*j);kappa=d*c;N=64
 assert v>=a and kappa*N*N*(v**3-a*v*v)>5*C and kappa*N*N*(w**3-a*w*w)<=5*C
 individual=min(v*v+2*a/N,a/2+2*a/N,F(17,64))
 asum=(U-alpha*L[k]-2*d*b)/kappa;joint=min(2*individual,(F(1,2)+F(2,N))*asum,F(9,32))
 assert individual==F(r["stripe_indiv_cap"]) and joint==F(r["stripe_sum_cap"])
 assert joint<=F(9,32) and r["joint_win"]==(joint<F(9,32)) and individual<F(17,64)
 print(j, "individual",float(individual),"joint",float(joint),"strict",r["joint_win"])
print("PASS all eight independent rational secants and strict grid root predecessors")