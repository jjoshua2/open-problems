"""Rebuild the response checkpoints without needing any old sampled configurations."""
from compare import *
import time
J=Path('joint/data')
def store(key,a):(J/(key+'.json')).write_text(json.dumps(a,allow_nan=False,indent=1)+'\n')
def getj(key):return json.loads((J/(key+'.json')).read_text())
def label(id):
    r=int(id[1:])
    tag={'F':'interpfluid64_32' if r==32 else 'dipbf64_30','C':'interpcrystal64_32' if r==32 else 'dipcrystal64_30','B':'dipfollow90','X':'dipcrystal54_90','S':f'softbare{r}_30'}[id[0]]
    return tag
class Parent(Trial):
    def __init__(self,id):
        self.name=id;self.tag=label(id);self.r=30 if id[0]=='S' else int(id[1:])
        self.key=key=dict(C='sites',X='sites',S='square',F='twist',B='cube')[id[0]]
        self.crystal=key=='sites';self.d=3 if id[0] in 'XB' else 2
        self.n=int(id[1:]) if key=='square' else 54 if self.d==3 else 64
        self.K=5e5/self.n/self.r**2
        self.s=None
        self.lib=lib=ct.CDLL('./response/'+key+'.so')
        self.orig=result('q'+self.tag);self.steps=result('alt'+self.tag)
        self.p=np.array(self.orig['params'])
        self.alt=np.array(self.steps[-1]['params'])
        if id in ('F31','F33','C31','C33'):
            self.alt=np.array(result('local'+id)['params'])
            self.p[:42]+=self.alt[:42]-np.array(self.steps[-1]['params'])[:42]
        self.base=len(self.p)-31-(16 if key=='twist' else 0)
        if self.crystal or key=='twist':
            self.s=System(self.d,self.r,'crystal' if self.crystal else 'fluid')
            if key=='twist':init(self.s)
            self.s.size=self.base+31
            lib.fermion.argtypes=fn.argtypes;lib.fermion.restype=None
        else:
            lib.sample.argtypes=[I,I,I,D,V,I,I,I,I,I,D,V,V,V,V];lib.sample.restype=None
def drawsave(m,p,key,seed,spec,check=None):
    t=time.time();y=m.draw(p,seed,*spec);a=desc(y)
    l,s,e=m.evalenergy(p,y[:2,:12])
    np.testing.assert_allclose(l,y[:2,:12,0],rtol=0,atol=1e-7)
    np.testing.assert_allclose(e,y[:2,:12,5],rtol=0,atol=1e-5)
    np.save(cache/key,y);meta=dict(spec=spec,seed=seed,stats=a,params=p.tolist(),seconds=time.time()-t)
    if check is not None:meta['oldE']=check
    if m.s:meta['peaks']=m.s.peaks(y)
    store(key,meta);print(key,a['E'],check,meta['seconds'],flush=True)
    return y
if __name__=='__main__':
    for item in sys.argv[1:]:
        kind,id=item[0],item[1:];m=Parent(id)
        if kind=='q':drawsave(m,m.p,item,m.orig['seed'],[16,640,2400,6],m.orig['stats']['E'])
        elif kind=='a':drawsave(m,m.alt,item,m.steps[-1]['seed'],m.steps[-1]['spec'],m.steps[-1]['stats']['E'])
        elif kind=='f':drawsave(m,m.alt,item,110000000+1000*m.r+{'F':0,'C':100,'B':200,'X':300,'S':m.n*10}[id[0]],[16,640,2600,6])
