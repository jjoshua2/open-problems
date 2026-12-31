"""Hartree-Fock determinants of heavy atoms with all electrons: both samplers, 65,536 samples each."""
import sys,time,json; sys.path[:0]=['/root/w/frozen3']
import jax; jax.config.update("jax_enable_x64",True)
from qrec_verify import atoms as A, instance as I
for name in sys.argv[1:]:
    d=I.load(name); m,v,e,i=A.uhf_model(d,'cc-pvdz')
    for second in (False,True):
        t=time.time(); c=A.evaluate(d,m,v,seed=11,second=second,min_samples=2**16,max_hours=3,log=print)
        json.dump(c,open(name.split('/')[1]+f'_{int(second)}.json','w'),default=str)
        print(name,second,'exact',e,'got',c['energy_total'],c['sigma_total'],'z',(c['energy_total']-e)/c['sigma_total'],c['status'],[(g['name'],g['status'],g['detail'][:90]) for g in c['gates'] if g['status']!='pass'],round(time.time()-t),'s',flush=True)
