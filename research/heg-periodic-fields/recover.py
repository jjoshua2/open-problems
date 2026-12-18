"""Exploratory small refit on the cells that lost against the older layer.
Only the first bank supplies training data. The independent confirmation uses new chains.
"""
from train import *
from validate import *
from direct import diagnostic, scan
names=['21_20','21_40','37_20','26_30']
def update(item):
 g=Gas(*map(int,item.split('_')))
 y=bank(g,31000)[:,:384]
 c,obj=learn(g,y)
 np.save('model/'+item+'_refit',c)
 print(item,obj,flush=True)
 return c.tolist()

def confirm(item,m):
 g=Gas(*map(int,item.split('_')))
 y=g.draw(seed=95000,count=1024)
 models={'refit':np.array(m),'old_transfer':forecast(g.n,g.r)['primary']}
 D=compute(g,y,models)
 ans,z=assess(g,y,D)
 ans['labels']=['base','grok']+list(models)
 ans['compression_max']=compression(g,models['refit'])
 ans['pass'] &= ans['compression_max']<0
 ans['equilibrium']=scan(g,models['refit'],y[:,::32,7:].reshape(-1,g.n*g.d))
 ans['err']=diagnostic(g,models['refit'],y)
 print(item,np.round(ans['all_energy'],2),ans['gain'],ans['se'],flush=True)
 return ans
if __name__=='__main__':
 if 'fit' in sys.argv:
    json.dump({item:update(item) for item in names},open('refit.json','w'),indent=1)
 else:
    models=json.load(open('refit.json'))
    json.dump({k:confirm(k,v) for k,v in models.items()},open('results/recovery.json','w'),indent=1)
