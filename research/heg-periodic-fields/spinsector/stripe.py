"""Collinear antiferromagnetic stripes in the two 128-electron twist cells."""
import largecell as lc,transport as tr,momentum as mom,inspect
from compete import *
folder=Path('spinsector/data')
def save(k,x):
    (folder/(k+'.json')).write_text(json.dumps(x,indent=1,allow_nan=False,default=lambda u:u.tolist())+'\n')
def load(k):
    p=folder/(k+'.json')
    if p.exists():return json.loads(p.read_text())
    return lc.load(k)
def adapt(m,name,rules):
    s=inspect.getsource(getattr(m,name))
    for orig,target in rules:
        assert s.count(orig)==1,orig
        s=s.replace(orig,target)
    d=dict(vars(m),load=load,save=save);exec(s,d);return d[name]
def run(j):
    fn=adapt(lc,'run',[("assert name in ['PM','FM','WCfm']","assert name=='stripe'"),
      ("if name=='WCfm':site=np.ascontiguousarray(X)", """key=np.rint(X@np.linalg.inv(fc.a)).astype(int)
    assert (fc.U[:,0]%2==0).all()
    site=np.ascontiguousarray(X[np.argsort(key[:,0]%2,kind='stable')])
    assert (key[:,0]%2).sum()==u"""),
      ("    v=x[1].copy()", """    for i in range(ch):
        x[i]=site+rng.normal(size=site.shape)*(.44 if i%2==0 else .29)
    v=x[1].copy()"""),("free=(site*site).sum()/128 if name!='WCfm' else None","free=None")])
    fn('stripe',j,241000000+1000*j)
    analyze('Lstripe'+str(j))
def analyze(k):
    adapt(tr,'process',[])(k)
    project=adapt(mom,'project',[("if key.startswith('stripe')","if 'stripe' in key"),("'LWCfm1':400","'LWCfm1':400,'Lstripe0':500,'Lstripe1':600")])
    project(k)
if __name__=='__main__':
    for j in (0,1):run(j)
