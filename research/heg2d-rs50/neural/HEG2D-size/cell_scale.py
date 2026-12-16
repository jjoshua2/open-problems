# SPDX-License-Identifier: Apache-2.0
"""Retrospective one-dimensional transfer without fitting to destination energy."""
from cell_cross import *
def generate_scale(name):
    src=json.loads((root/'scan.json').read_text())['tri']
    test=json.loads((root/'transfer.json').read_text())
    r=source(name)[1]
    data={}
    pressure={}
    for m,l,f,s in pressure_data(name):
        if m==32:continue
        key='old' if m==16 else 'fit'
        label=str(m)+key
        b=vector(r,m,key)
        t=bank(name,m)
        data[label+'_base']=cost(*t,b)
        pressure[label+'_base']=press(l,f,s,b)
        for tag in test[label]:
            a=test[label][tag]
            factor=a['source'][1]/a['target'][1]
            v=np.array(src[label][tag]['v'])*np.sqrt(r/42)
            for mode,scale in [('copy',1.),('price',factor),('norm',np.sqrt(factor))]:
                k=label+'_'+tag+'_'+mode
                x=b+scale*v
                data[k]=cost(*t,x)
                pressure[k]=press(l,f,s,x)
    np.savez_compressed(root/(name+'_scale.npz'),**data)
    save(root/(name+'_stress.json'),pressure)
def score_scale(name):
    z=dict(np.load(root/(name+'_scale.npz')))
    p=json.loads((root/(name+'_stress.json')).read_text())
    ok=safety(name)['ok']
    out={}
    for k,x in z.items():
        if k.endswith('base'):continue
        prefix,tag,mode=k.split('_')
        key=prefix+'_base'
        y=compare([z[key],x],{0:1,1:-1},ok and max(p[k],p[key])<0)
        out[k]=dict(arm=describe(x),vsbase=y)
        if mode!='copy':
            old=prefix+'_'+tag+'_copy'
            out[k]['vscopy']=compare([z[old],x],{0:1,1:-1},ok and max(p[k],p[old])<0)
        if tag=='four':print(name,k,np.round(y['value'],3),y['admit'],flush=True)
    return out
if __name__=='__main__':
    for n in sys.argv[1:]:
        generate_scale(n)
        save(root/(n+'_scale.json'),score_scale(n))
