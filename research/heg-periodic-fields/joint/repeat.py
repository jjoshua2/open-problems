"""Fresh starts for the largest split discrepancy of the 3-round comparison."""
from bridge2 import *
m=Parent('F30');p=np.array(getj('stepsF30')[-1]['params'])
a=drawsave(m,p,'repeatF30',136003000,[24,864,4400,7])
b=drawsave(m,m.alt,'repeatAltF30',136003100,[24,864,4400,7])
a=a[:,::2];b=b[:,::2]
l,s,e=m.evalenergy(m.alt,a)
v,t,f=m.evalenergy(p,b)
out=combine([(v-b[:,:,0],t*b[:,:,1],b[:,:,5],f),(a[:,:,0]-l,s*a[:,:,1],e,a[:,:,5])])
store('repeatBridgeF30',out);print(out)
