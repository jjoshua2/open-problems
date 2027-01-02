from fractions import Fraction as F
N=200
def chi(s):return 1-10*s**3+15*s**4-6*s**5
best={'q':F(0),'alpha':F(0),'one_minus_S_q':F(0),'S_q':F(0),'diagonal_combined':F(0)}
cell={}
for i in range(N):
    a,b=F(i,N),F(i+1,N);z=max(a,min(b,F(1,2)));x,y=chi(b),chi(a)
    trig=120*z*z*(1-z)**2
    for j in range(N):
        p0,p1=F(j,N),F(j+1,N);C0,C1=x*p0,y*p1;S0,S1=C0**4,C1**4
        q=trig*y*y*p1**3
        vals={'q':q,'alpha':q*C1,'one_minus_S_q':q*(1-S0),'S_q':q*S1,'diagonal_combined':q*max(abs(1-2*S0),abs(1-2*S1))}
        for k,v in vals.items():
            if v>best[k]:best[k]=v;cell[k]=(i,j)
assert best['diagonal_combined']<F(21,10)
assert best['one_minus_S_q']<F(3)
assert best['S_q']<F(5,2)
for k in best: print(k,cell[k],-((-best[k]*10**6).numerator//(-best[k]*10**6).denominator),str(best[k]))
