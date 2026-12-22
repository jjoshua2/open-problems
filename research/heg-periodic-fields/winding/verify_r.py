"""Native and independent AD test. Reuse the exact trace and cache tests from competition."""
import adcheck as ad,rtrial,inspect,sys
from bridge_wc import store,load
env=dict(vars(ad),candidate=rtrial,load=load)
s=inspect.getsource(ad.check).replace('label.startswith("direct");tag=label[6:]','label.startswith("newR");tag=label[4:]')
s=s.replace("z=json.loads(Path('competition/data/'+label+'.json').read_text());p=np.array(z['p'])","p=np.array(json.loads(Path('winding/data/'+label+'.json').read_text())['p'])")
s=s.replace("'./competition/direct'","'./spinsector/wide'")
exec(s,env)
for tag in ['mixS74','slopeS114']:store('adR'+tag,env['check']('newR'+tag))
