import opt128
from opt128 import *
m=Cell128('stripe',32,0)
y=m.draw(m.p,5,4,30,300,5)
q,info=fitstep(m,m.p,y[:,::2])
print(info)
