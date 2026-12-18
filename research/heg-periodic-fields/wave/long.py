from check import *
g,c,o,s=init('14_90')
fn=Fast(g,c,o,s)
x,t=fn.walk(441000,count=1536)
np.save(cache/'rw441000',x)
save('walk441000',dict(step=t[0],accept=t[1],seed=441000,old=False))
