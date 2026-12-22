"""Use competition's AD with the new parameters, without editing its files."""
import adcheck as ad,trials,inspect,sys
from stripe import save
env=dict(vars(ad),candidate=trials)
exec(inspect.getsource(ad.cube),env)
s=inspect.getsource(ad.check).replace('label.startswith("direct");tag=label[6:]','label.startswith("fresh");tag=label[5:].replace("direct","")')
s=s.replace("z=json.loads(Path('competition/data/'+label+'.json').read_text());p=np.array(z['p'])","u=json.loads(Path('spinsector/data/'+label+'.json').read_text());p=np.array(u['p'])")
s=s.replace("'./competition/direct' if updated", "('./competition/direct' if a.n==54 else './spinsector/wide') if updated")
exec(s,env)
for k in sys.argv[1:]:save('ad'+k,env['check'](k))
