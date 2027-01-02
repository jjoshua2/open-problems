from fractions import Fraction as F
G=F(4,5);A=F(1,2)+G**2
floor=-F(2449,6400);v=F(1,2)/G**2
assert v==F(25,32) and A/4-F(1,8)==F(4,25)
assert -A/4-(F(1,4)**2)/(4*(A/4-F(1,8)))==floor
assert F(1)+F(7,10)+F(7,10)**2/2+F(7,10)**3/6>2
rows=[('64P',F(-12817209,31250000)),('100P',F(-655736149,1562500000)),('144P',F(-310245383,750000000)),('196P',F(-1255736149,3062500000)),('256P',F(-430736149,1000000000)),('324P',F(-178995383,421875000)),('400O',F(-655736149,1562500000))]
for k,U in rows:
 assert U<floor
 t=F(10,7)*(floor-U);d=t.numerator*100000//t.denominator;assert F(d,100000)<=t<F(d+1,100000)
 print(k,str(U),str(t),f'{d//100000}.{d%100000:05d}')
def f(g):
 return -F(1,8)-g*g/4-F(1,16)/g**2
def margin(g):return g/2+f(g)
cut=F(151,200);assert cut**2>F(1,2) and margin(cut)>0
assert f(G)==floor and F(10,7)*margin(G)==F(111,4480)
assert F(2,1)*F(7,10)**2<1
print('uniform',cut,margin(cut),F(10,7)*margin(cut),'at g=.8',F(10,7)*margin(G))
