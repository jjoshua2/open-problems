from fractions import Fraction as F
import random
R=random.Random(881);n=0
for _ in range(300):
 E=[F(R.randrange(-40,41),10)for _ in range(32)];mu=F(R.randrange(-40,41),10);E += [mu,mu,mu-F(1,10),mu+F(1,10)]
 A=F(R.randrange(1,41),10);B=F(R.randrange(1,41),10);tm=mu-F(R.randrange(0,31),10);tp=mu+F(R.randrange(0,31),10);ta=4*(A-1);tb=4*(1-B);pa=A*tp-mu;pb=mu-B*tm
 I=lambda t:sum((min(e-t,0)for e in E),F(0))/len(E);p=F(sum(e<mu for e in E),len(E))
 # minimize over actual particle occupation n=0,1 directly using K−μN−price, not excitation residual expression.
 g=[]
 for e in E:
  F0=e<mu
  g.append(min((e-mu)*occ-(pb-tb*e/4)*(1-occ) if F0 else (e-mu)*occ-(pa-ta*e/4)*occ for occ in (0,1)))
 lit=sum(g,F(0))/len(E);new=(1-A-B)*I(mu)+B*I(tm)+A*I(tp)+(A*(tp-mu)-B*(mu-tm))*p
 assert lit==new
 n+=1
print('Independent literal occupation-minimum exact identity PASS',n,'finite bands incl threshold equalities and signed prices')
