from fractions import Fraction as F
def mm(A,B):return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)]for a in A]
def tr(A):return list(map(list,zip(*A)))
def add(A,B):return [[x+y for x,y in zip(a,b)]for a,b in zip(A,B)]
def sc(A,t):return [[t*x for x in a]for a in A]
def sub(A,B):return add(A,sc(B,-1))
c,s=F(12,13),F(5,13);R=[[c,-s],[s,c]];D=[[F(1),0],[0,F(-1)]];B=mm(mm(R,D),tr(R));u=F(5,12)
delta=sub(D,B);sigma=add(D,B);assert mm(delta,delta)==sc(mm(sigma,sigma),u*u)
# Negative spectral projectors, exact squared norm.
I=[[F(1),0],[0,F(1)]];P=sc(sub(I,D),F(1,2));Q=sc(sub(I,B),F(1,2));assert mm(sub(P,Q),sub(P,Q))==sc(I,s*s)
# Add high eigenvalues ±100->±200: relative ratio1/3<5/12, global perturbation norm at least100.
print('S179 relative u',u,'projector distance',s,'single rotated mode overlap²',c*c,'rank2 fidelity² lower',(1-s*s)**2,'actual',c*c,'absolute change high sector',100)
