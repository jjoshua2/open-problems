import env, sys, time
import tri_build, compete
env.fix()
import largecell
largecell.build()
from compete import *
for name,r in [('PM',32),('stripe',32)]:
    m=Cell(name,r); t=time.time()
    y=m.draw(m.p,12345,4,40,300,6)
    dt=time.time()-t
    print(name,r,y.shape,'E',desc(y)['E'],'sec',dt, 'per sweep-chain', dt/(4*(300+40*6)), flush=True)
