# SPDX-License-Identifier: Apache-2.0
"""Keep every input coefficient fixed while changing two Fermi disks at N=26."""
from base import _closed_shell
from spin_hole import *
import wave_width as ww
import sys
folder=Path('spin26')
def file(name):return folder/(cells[name]+'_model.npz')
def instance(name):
    k=cells[name]
    n,r,u,L=box(k)
    _closed_shell(u,L)
    _closed_shell(n-u,L)
    return dict(instance_id='HEG2D/square_'+k,model='HEG2D',lattice='square',boundary='P',n_sites=n,
                params=dict(rs=r,N_up=u,N_dn=n-u,twist='Gamma'))
def plan():
    ref=closures('equal')['base']
    anchor=read('wave_results/test50b')['direct']
    base=np.array([anchor[j][0] for j in dp.labels])
    out={}
    for name,k in cells.items():
        a=model(name)
        b=closures(name)
        mat=solve(k,cells['equal'],params())
        shift=b['hole']-ref
        old=ww.price(k,22,'quadrature')
        abs0=base+shift
        abs0[2]=old
        abs0[3]=sum(abs0[:3])
        # Purely imposed charge change at fixed spin. Full strain, undo the plain eight-shell mismatch.
        imposed=b['base']-b['plain']
        out[name]=dict(scalar=a,closures=b,matrix=mat,spin_change=shift,absolute=abs0,
                       imposed=imposed,correction=(a['charge']-a['spin'])/26)
    return out
def setup():
    folder.mkdir(exist_ok=True)
    p=params()
    for name,k in cells.items():
        save('instances/'+k+'.json',instance(name))
        np.savez(file(name),**p)
    d=plan()
    save('spin_forecasts.json',d)
    for name,y in d.items():
        print(name,*[np.round(y[j],3) for j in ['absolute','spin_change','imposed']])
def sample(name):
    import holdout
    holdout.rare40=cells[name]
    holdout.long_run()
    holdout.sample(cells[name],1780500+100*labels.index(name),str(folder),file(name))
if __name__=='__main__':
    if sys.argv[1]=='setup':setup()
    else:sample(sys.argv[1])
