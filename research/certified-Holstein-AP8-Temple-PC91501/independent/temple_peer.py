from fractions import Fraction as F
N=10846431479180685183458962640
H=-494083648826721732081304751200
S=22507183190375449087645055469504
mu=F(H,4*N);V=F(S,16*N)-mu*mu;beta=F(-11177345839943,10**12)
assert mu<beta and V>0
L=mu-V/(beta-mu)
u=F(-11388161391493,10**12);l=F(-11398161391492,10**12)
assert l<=L<l+F(1,10**12) and mu<=u<mu+F(1,10**12)
Slo=F(-10691606481268,10**12);Shi=F(-10691606481267,10**12)
glo=Slo-u;ghi=Shi-l
assert ghi-glo==F(1,100)
print('mu',mu,'variance',V,'beta',beta,'L',L,'l',l,'u',u,'gap',glo,ghi,'width',ghi-glo)
# beta threshold, directed floor slack
bstar=mu+V/(mu-l)
assert beta>=bstar
print('beta slack',beta-bstar,'floor slack',L-l)
