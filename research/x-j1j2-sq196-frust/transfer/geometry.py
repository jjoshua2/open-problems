"""Bond lists validated independently with qrec_verify.hamiltonians."""
from pathlib import Path
import numpy as np
from cells import cell as square
from opt import cluster


def cell(name):
    if name.startswith(('sq-','tri-','ss-')):
        return square(name)
    if name.startswith('shuriken_'):
        side=int(np.sqrt(int(name.split('_')[1])//6))
        kind,ext='shuriken',(side,side)
    else:
        kind,dims=name.split('_')[0].split('-')
        ext=tuple(map(int,dims.split('x')))
    n,b,*_=cluster(kind,ext)
    return n,1,b,np.ones(len(b))


def matrix(name):
    a,b,edges,j=cell(name)
    k=np.zeros((a*b,a*b))
    for (u,v),w in zip(edges,j):
        k[u,v]+=w
        k[v,u]+=w
    return k


def instance(name):
    if name.startswith(('sq-', 'tri-')):
        kind,ext,q=name.split('-')
        lattice='square' if kind=='sq' else 'triangular'
        return f"J1J2/{lattice}_{np.prod(list(map(int,ext.split('x'))))}_P_{q}"
    return "Heisenberg/"+name+"_P"


def check():
    from qrec_verify import hamiltonians as H,instance as I
    import json
    for path in sorted(Path('instances').glob('*/*.json')):
        inst=json.loads(path.read_text())
        name=path.stem[:-2]
        if inst['model']=='J1J2':
            side=int(np.sqrt(inst['n_sites']))
            prefix={'square':'sq','triangular':'tri'}[inst['lattice']]
            name=f"{prefix}-{side}x{side}-{inst['params']['J2']}"
        assert instance(name)==inst['instance_id']
        l=H.spin_lattice(inst)
        k=np.zeros((l['n'],l['n']))
        for group,c in [('nn',l['J1']),('nnn',l['J2'])]:
            for i,j,_ in l[group]:
                k[i,j]+=c
                k[j,i]+=c
        np.testing.assert_array_equal(matrix(name),k)
        print(name,len(l['nn']),len(l['nnn']),I.record(inst)['energy']/I.per_site_divisor(inst))
    for path in sorted(Path("lattices").glob("*-state.npz")):
        name=path.name.split('-state.npz')[0]
        z=np.load(path)
        np.testing.assert_array_equal(matrix(name),z['K'])
        x=np.load(Path("lattices")/(name+"-configs.npz"))['x'].astype(np.int32)
        tw=np.array([z['t'],z['m'],z['q'],z['s'],z['w'],.2,0.,z['k']])
        np.savez_compressed(Path("inputs")/(name+".npz"),name=name,x=x,tw=tw,f=z['f'])


if __name__=='__main__':
    check()
