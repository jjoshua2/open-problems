# SPDX-License-Identifier: Apache-2.0
"""Explore a finite mixed difference across four sizes and several densities."""
from coupling import contrasts,case,stats,evaluate,spectral,save,np
from report import dev,held,old,Path,unpack
from compact import simple
from analyze import plain

def cell(key,first=False):
    def part(x):return x[:len(x)//2] if first else x[len(x)//2:]
    if key in plain:
        rs,full,base=case(key)
        a=spectral
        half=unpack(np.load('archive/'+key+'_half.npz')['z'])
    elif key.startswith('n'):
        rs,full,base=case(key)
        _,half,_=case(key,0)
        a=spectral
    else:
        source=old if key in dev else Path('../HEG2D-repair')
        data=np.load(source/'archive'/(key+'.npz'))
        half,full=[unpack(data['z'][:,:,i]) for i in [0,1]]
        a=simple
        rs=int(key.split('_')[-1])
    def test(row,m):
        return stats(evaluate(tuple(part(x) for x in row),m*a))
    def short(m):return test(half,m) if key not in plain else stats(evaluate(tuple(part(x) for x in half),m*simple))
    out=contrasts([short(1.),test(full,.5),short(2.),test(full,1.)])
    out['scaled']=(4*np.array(out['interaction'])*(rs/50)**1.5).tolist()
    print(key,np.round(out['interaction'],2),np.round(out['scaled'],2),round(min(out['ess']),2))
    return out
def scaling(rows):
    def mean(rs):
        pairs=np.array([rows[k]['interaction'] for k in dev if int(k.split('_')[0]) in (21,26) and k.endswith('_'+str(rs))])
        assert len(pairs)==2
        return pairs[:,0].mean(),np.linalg.norm(pairs[:,1])/2
    a,da=mean(10)
    b,db=mean(20)
    power=np.log2(a/b)
    dp=np.hypot(da/a,db/b)/np.log(2)
    result=dict(at10=[a,da],at20=[b,db],power=[power,dp])
    for rs in (5,10,20,30,40,50):
        f=np.log2(10/rs)
        m=a*(10/rs)**power
        dm=m*np.hypot((1+f)*da/a,f*db/b)
        result[str(rs)]=dict(rounded=150*(10/rs)**(4/3),fit=[m,dm],linear=a*10/rs,threehalves=a*(10/rs)**1.5)
    return result
if __name__=='__main__':
    rows={k:cell(k) for k in plain+dev+held+[f'n{rs}_{s}' for rs in [30,40,50] for s in [.5,1.]]}
    save('size.json',rows)
    save('scaling.json',scaling(rows))
    save('scaling_check.json',{k:cell(k,True) for k in plain+dev+held})
