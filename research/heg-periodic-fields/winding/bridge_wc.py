"""Save signed translation overlap and kinetic kernels using the previous MC quadrature."""
import momentum as mom
from stripe import *
from three import fc
root=Path('winding/data')
def store(k,z):
    (root/(k+'.json')).write_text(json.dumps(z,indent=1,allow_nan=False,default=lambda a:a.tolist())+'\n')
def readout(k):return json.loads((root/(k+'.json')).read_text())
def bridge(k):
    def hold(tag,z):
        assert abs(z['rows'][32]['E'][0]-load(tag)['rows']['32']['E'][0])<1.e-6
    env=dict(vars(mom),save=hold)
    src=inspect.getsource(mom.project).replace('    for rs in [30,31,32,33]:',"""    np.savez(cache/('weight'+key+'.npz'),a=a,b=b*5e5/n/32**2)
    for rs in [30,31,32,33]:""")
    exec(src,env);env['project'](k)
if __name__=='__main__':
    for k in sys.argv[1:]:bridge(k)
