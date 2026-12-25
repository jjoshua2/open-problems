from fractions import Fraction as F
U={1:-F(46031047701,100000000000),2:-F(145573223,500000000),4:-F(4003314469,25000000000)}
oldU={1:-F(285097013,625000000),2:-F(2891613809,10000000000),4:-F(1597047107,10000000000)}
L={1:(0,-F(791053391,10**9)),2:(1,-F(2541499086547,4800000000000)),4:(2,-F(1603097,4800000))}
N=64
def m2(V,u,T):
 k,l=L[V]; I=(u+F(7,10)*T-l)/(V-k);c=1-2*I
 return max(F(1,N),(1+4*c)/N,8*c/N,1-8*I)
def neg(V,u,T):
 u+=F(658,1000)*T
 return -u/4 if V>=2 else (-2*u+L[V][1])/4
for V in (1,2,4):
 assert U[V]<oldU[V]
 print('U',V,str(U[V]),'total',float(U[V]*N),'gain',float(oldU[V]-U[V]))
 print('ground M2',str(m2(V,U[V],F(0))),float(m2(V,U[V],F(0))),'old',float(m2(V,oldU[V],F(0))))
 print('ground local negativity',str(neg(V,U[V],F(0))),float(neg(V,U[V],F(0))),'old',float(neg(V,oldU[V],F(0))))
 for T in [F(1,10),F(1,5),F(3,10),F(1,2)]:
  print('GC M2',str(T),str(m2(V,U[V],T)),float(m2(V,U[V],T)))
 for T in [F(9,100),F(1,10),F(2,5),F(6,25)]:
  print('canonical neg',str(T),str(neg(V,U[V],T)),float(neg(V,U[V],T)))
# V4 domain wall actual canonical temperature (entropy .658)
for T in [F(0),F(1,10),F(11,100)]:
 v=1-8*(U[4]+F(658,1000)*T-L[4][1])/2
 print('V4 canonical domain',str(T),str(v),float(v))
nom={1:F('-29.38006427648373')/64,2:F('-18.633949712984474')/64,4:F('-10.248601642408376')/64}
for V in (1,2,4):print('nominal DMRG comparator',V,str(nom[V]-U[V]),float(nom[V]-U[V]))
assert nom[1]>U[1] and nom[2]<U[2] and nom[4]<U[4]
