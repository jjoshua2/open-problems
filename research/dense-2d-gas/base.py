import sys,numpy as np,dense,lawtest,json
co=np.array(json.load(open('law.json')))
def run(tag,cell,s,g):
    X=dense.warm(g,s,128,9,.12,8); A,a=dense.sample(g,s,X,40 if g.n<50 else 8,9,.12,8,2,False); print(cell,tag,'E %.1f +- %.1f sd %.0f acc %.2f'%(*dense.stat(A['E']),a),flush=True)
for a in sys.argv[1:]:
    tag,cell=a.split(':'); g=dense.gas(cell)
    if tag=='rpa': run(tag,cell,lawtest.build(cell,np.array([1.,0,1,0,0,1,0,1,0,1]))[1],g)
    if tag=='law': run(tag,cell,lawtest.build(cell,co[0]+co[1]*g.rs)[1],g)
    if tag=='nobackflow': t=co[0]+co[1]*g.rs; t[[6,8]]=0; run(tag,cell,lawtest.build(cell,t)[1],g)
    if tag.startswith('scale'): f,r=tag[5:].split(','); r=float(r); z=dict(np.load(f)); z['c'][1:]*=r; z['eta']*=r*eval('1') ; o=dense.gas(cell.split('b')[0]+'b'+str(g.rs/r)); import eg; z['eta']=z['eta']/eg.etascale(o)*eg.etascale(g); run('scaled',cell,z,g)
