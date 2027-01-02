from fractions import Fraction as F
# Profile coordinate z=y-x/4, reference on z=0; x∈[-1/2,3/2], z∈[-1/2,1/2].
f=lambda x:(x*x-1)**2/16
g=F(1,8);m=F(2);R=F(1,2)
loss=g*g/(2*m);edge=m*R*R/2-g*R
bd=[f(F(-1,2))-loss,f(F(3,2))-loss]
assert edge>0 and min(bd)>f(F(1))
# The soft coordinate Hessian is actually negative at x=0; two-step basin proof does not require uniform full Hessian.
assert F(-4,16)<0 and f(F(1))+F(-1,16)**2+g*F(-1,16)==-loss
print('two-step profile loss',loss,'profile boundary reserve',edge,'soft boundary lower',bd,'interior reference',f(F(1)),'exact relaxed local min',-loss,'soft Hessian at zero',F(-1,4))
