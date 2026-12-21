"""Follow the original 54-electron SJB fluid family into the proposed crossing region."""
import sys
sys.path.insert(0,'origins')
from midpoint import *
from nodal import tangent as nodestep,basis,compare
from confirm54 import repeats
from peaks import measure
alt=ct.CDLL('./origins/initial3.so');alt.sample.argtypes=lib.sample.argtypes;alt.sample.restype=None
def sample(p,r,seed,test=False):
    n=54
    h=(20,800) if test else (12,320)
    y=np.empty((*h,7+3*n));step=.18*(30/r)**.24*(14/n)**.10
    alt.sample(3,n,n//2,r,p.ctypes.data,seed,h[0],3400 if test else 1650,h[1],6 if test else 5,step,None,y.ctypes.data,None,None)
    return y
def run(r):
    n=54
    p0=dim(state54.weights(90,'second'),90);p1=dim(state54.weights(30,'post'),30)
    p=restore(p0+(p0-p1)*((np.sqrt(r)-np.sqrt(90))/(np.sqrt(90)-np.sqrt(30))),r)
    record=[];out=Path('lattice/data')/('fluid%d.json'%r)
    for i in range(6):
        seed=34000000+10000*i+r*10
        y=sample(p,r,seed,i==5)
        row=dict(params=p.tolist(),seed=seed,walk=stats(y),repeat=repeats(y))
        print(r,i,row['walk'],row['repeat'],flush=True)
        if i==2:
            # First eight chains only. Retain the step unconditionally.
            t,row['node']=nodestep(n,r,p,y[:8,::2]);q=p+t@basis(p)
            row['held']=compare(p,q,n,r,y[8:]);p=q
        elif i<5:p,row['amp']=update(y,n,r,p)
        else:
            row['groups']=[stats(y[z::2]) for z in range(2)]
            g=6*np.pi/((4*np.pi*n/3)**(1/3))*np.array([[1,1,0],[1,-1,0],[1,0,1],[1,0,-1],[0,1,1],[0,1,-1]])
            v=measure(y[:,:,7:].reshape(-1,162),g).reshape(*y.shape[:2],2).mean(1)
            row['peaks']=[jk(leave(col)) for col in v.T]
            np.save(cache/('follow%d'%r),y)
        record.append(row);out.write_text(json.dumps(record,indent=1))
if __name__=='__main__':
    for r in sys.argv[1:]:run(int(r))
