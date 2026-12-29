"""Run from transfer with PYTHONPATH=. and the qrec_verify source."""
import json
import sys
from pathlib import Path
import numpy as np
import geometry
from qrec_verify.hamiltonians import spin_lattice
from qrec_verify.instance import record,per_site_divisor

def check(name):
    inst=json.loads(Path('instances',geometry.instance(name)+'.json').read_text())
    assert inst['instance_id']==geometry.instance(name)
    l=spin_lattice(inst)
    k=np.zeros((l['n'],l['n']))
    for g,c in [('nn',l['J1']),('nnn',l['J2'])]:
        for i,j,_ in l[g]:
            k[i,j]+=c
            k[j,i]+=c
    np.testing.assert_array_equal(k,geometry.matrix(name))
    print(name,record(inst)['energy']/per_site_divisor(inst))
    return k

def main(root):
    for entry in sorted((root/'entry').glob("*/state.npz")):
        name=entry.parent.name
        K=check(name)
        old=np.load(entry)
        new=np.load(root/'second'/'entry'/name/'state.npz')
        b=old['bonds']
        mat=np.zeros_like(K)
        mat[b[:,0],b[:,1]]=1
        np.testing.assert_array_equal(mat+mat.T,K)
        np.testing.assert_array_equal(new['K'],K)
        same=np.array_equal(new['f'],old['f'])
        x=np.load(entry.with_name('configs.npz'))['x'].astype(np.int32)
        assert np.all(x.sum(1)==0) and np.all(abs(x)==1)
        tw=np.array([new['t'],new['m'],new['q'],new['s'],new['w'],.2,0.,1e-9])
        oldtw=np.array([old['t'],old['m'],old['q'],2.])
        tag='extend/'+name
        if not same:
            # Original 256 host differs. Start from the old host's energy center.
            assert name=='pyrochlore-4x4x4_256'
            ns=np.load(root/'second'/'entry'/name/'configs.npz')['x'].astype(np.int32)
            np.savez_compressed(tag+'-new.npz',name=name,x=ns,f=new['f'],tw=tw)
            tw[1:3]=oldtw[1:3]
        elif len(K)<=192:
            np.testing.assert_array_equal(np.load('inputs/'+name+'.npz')['f'],old['f'])
        print(name,'host identical:',same,'t=',oldtw[0])
        np.savez_compressed(tag+'.npz',name=name,x=x,f=old['f'],tw=tw,oldtw=oldtw)

if __name__=='__main__':
    main(Path(sys.argv[1]))
