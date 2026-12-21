from four import *
from pathlib import Path
import importlib.util
s=Path('return/evaluator.py').read_text()
s=s[:s.index('def params_for')]+s[s.index('def angular'):]
s=s.replace('        return sign,J+', '''        J+=local_log(xp,pos,up,L,params['local'],params['local_mu'])
        J+=correction(xp,pos,L,params['shell_mu'],params['shell_w'])
        return sign,J+''')
s=s.replace("    return jax.vmap","    if (n,r)!=(74,30):raise ValueError('74/30 weights only')\n    return jax.vmap")
s+='\n'+Path('melt/correction.py').read_text().split("if __name__")[0].replace("def correction(","def local_log(")
s+='\n'+Path('order/shell.py').read_text()
Path('order/state2.py').write_text(s)
import state2
p=draw.weights2(74,30)
z=json.load(open('melt/data/frozen.json'));d=json.load(open(dest/'compact.json'))
p.update(local=np.array(z['models']['local'])[::2][:3],local_mu=np.array(z['mu'])[::2][:3],shell_w=np.array(d['weight']),shell_mu=np.array(d['mu']))
fn=state2.make(74,30)
y=np.load(cache/'compact74.npy')[:,0]
err=max(abs(fn(p,a[7:]*30)[1]-a[0]) for a in y)
assert err<1.e-7
print(err)
np.savez('order/compact74_30.npz',**p)
(dest/'package2.json').write_text(json.dumps(dict(err=err)))
