from fractions import Fraction as F
from math import factorial as fac,comb,isqrt
x=F(9,2);c=F(9,10)
# Independent alternating directed Taylor bound, not reciprocal positive Taylor.
u=sum((-x)**i/fac(i) for i in range(101))
l=u+(-x)**101/fac(101)
assert 0<l<u
for s in range(10):
    ns=range(max(0,7-s),10-s)
    w=[F(fac(n))*x**n for n in ns]
    # polynomial form via binomials, equivalent to normal order.
    P=[[sum((-1)**(n-j)*F(comb(n,j)*comb(k,j)*fac(j),fac(n)*fac(k))*x**-j for j in range(min(n,k)+1)) for k in ns] for n in ns]
    G=[[((c*c/w[i]) if i==j else 0)-u*sum(P[h][i]*w[h]*P[h][j] for h in range(len(w))) for j in range(len(w))] for i in range(len(w))]
    piv=[]
    for i in range(len(w)):
        pivot=G[i][i];assert pivot>0;piv.append(float(pivot))
        for k in range(i+1,len(w)):
            for j in range(i+1,len(w)):
                G[k][j]-=G[k][i]*G[i][j]/pivot
    print(s,list(ns),piv)
print('PASS all ten strict block norms c=9/10 using alternate LDL')
