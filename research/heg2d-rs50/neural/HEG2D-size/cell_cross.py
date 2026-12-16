# SPDX-License-Identifier: Apache-2.0
"""Square tests of the three frozen fits, including direct paired comparison."""
from cell_joint import *
testsets=['balance','dense','fresh','far']
def proposals(r,m,key):
    label=str(m)+key
    trained=json.loads((root/'joint.json').read_text())[label]
    out={'base':np.zeros(40)}
    for tag in ['radial','low','four','six','angular','all']:
        for train,method in [('metric','square'),('tri42','tri')]:
            v,_=update(get(train,m,key),joint_sets[tag],.1)
            out[method+'_'+tag]=v*np.sqrt(r/42)
        out['joint_'+tag]=np.array(trained[tag]['v'])*np.sqrt(r/42)
    for tag,k in [('iso',16),('flat',10)]:
        v=np.zeros(40)
        b=vector(r,m,key)
        v[k:k+6]=b[4:10]
        v[4:10]=-b[4:10]
        out[tag]=v
    return out
def pressure_data(name):
    tri,r,a,*_=source(name)
    x=positions(a[:8,0],26)[0]
    scales=np.array([1.,.85,.7,.55,.4,.3,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    center=geometry(tri)[0].sum(0)/2
    z=(center+scales[:,None,None,None]*(x-center)).reshape(-1,26,2)
    l=2*np.array([wave(pt,params0) for params0 in [params(tri,r,False)] for pt in z])[:,1]
    f=features(z,tri,r)[0]
    for i in range(1,33):
        d,H,_=tensor(tri)(z,np.zeros((len(z),52)))
        sg,ld=np.linalg.slogdet(np.eye(52)+H/8)
        assert (sg>0).all()
        l+=ld
        z+=d.reshape(z.shape)/8
        if i in [16,24,32]:yield i,l.copy(),f,scales
def press(l,f,scales,v):
    b=(l+2*f@v).reshape(-1,8)
    return (b[1:]-b[:1]+52*np.log(scales[1:,None])).max()
def dev_checks(name):
    sets={j:json.loads((root/(j+'.json')).read_text()) for j in ('scan','joint')}
    result={}
    for m,l,f,s in pressure_data(name):
        for key in (['old','fit'] if m==16 else ['fit']):
            label=str(m)+key
            b=vector(42,m,key)
            for method,rows in dict(**sets['scan'],joint=sets['joint']).items():
                for k,d in rows[label].items():
                    result[label+'_'+method+'_'+k]=press(l,f,s,b+d['v'])
    print(name,'max stress',max(result.values()))
    return result
def make(name):
    tri,r,*_=source(name)
    z={}
    checks={}
    for m,l,f,s in pressure_data(name):
        if m==32:continue
        key='old' if m==16 else 'fit'
        t=get(name,m,key)
        for tag,v in proposals(r,m,key).items():
            label=str(m)+'_'+tag
            z[label]=cost(*t,v)
            checks[label]=press(l,f,s,vector(r,m,key)+v)
    save(root/(name+'_pressure.json'),checks)
    np.savez_compressed(root/(name+'_cross.npz'),**z)
def score(name):
    z=dict(np.load(root/(name+'_cross.npz')))
    pressure=json.loads((root/(name+'_pressure.json')).read_text())
    safe=safety(name)['ok']
    out={}
    for m in ['16','24']:
        for k in z:
            if not k.startswith(m+'_') or k.endswith('base'):continue
            def gain(ref):
                a=m+'_'+ref
                return compare([z[a],z[k]],{0:1,1:-1},safe and pressure[a]<0 and pressure[k]<0)
            d=dict(vsbase=gain('base'),arm=describe(z[k]),pressure=pressure[k])
            if 'joint_' in k:d['vssquare']=gain(k[3:].replace('joint','square'))
            out[k]=d
            if k.endswith(('all','iso','flat')):
                print(name,k,*[(np.round(v['value'],3).tolist(),v['admit']) for h,v in d.items() if h.startswith('vs')],flush=True)
    return out
if __name__=='__main__':
    for n in sys.argv[1:]:
        if n in ['tri42','metric']:save(root/(n+'_dev.json'),dev_checks(n))
        else:
            make(n)
            save(root/(n+'_cross.json'),score(n))
