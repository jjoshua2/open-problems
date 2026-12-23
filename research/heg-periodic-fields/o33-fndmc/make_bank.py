import sys
sys.path.insert(0,'modes')
from verify import *
g,v,c=source('14_90')
fn=Model(g,v,field=c)
x,s=fn.sample(330090,chains=64,count=256)
np.save('/workspace/o33_14_rs90/init_bank.npy',x)
print(x.shape,s)
