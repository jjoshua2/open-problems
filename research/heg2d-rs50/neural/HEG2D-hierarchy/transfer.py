# SPDX-License-Identifier: Apache-2.0
"""Frozen coefficients across cells and one-step responses on split chains."""
from lock import *
coeff={k:np.array(a) for k,a in json.loads(Path('locked.json').read_text()).items()}
prior=['fresh37_P_37_0_40','fresh37_P_37_0_75','fresh42_P_21_21_50','648221','648222']
def summarize(values,control):
    s={k:stats(y) for k,y in values.items()}
    out={}
    for k,r in s.items():
        out[k]=dict(energy=r[0],overlap=r[3],peak=r[4],max_chain=r[5],
                    base=contrast(r,s['base']),vs_control=contrast(r,s[control]))
        if 'M1' in s:out[k]['vs_M1']=contrast(r,s['M1'])
        if k in ('M2','M3','M4'):out[k]['vs_previous']=contrast(r,s['M'+str(int(k[-1])-1)])
    return out
def run(label):
    base,rows=load(label)
    values={'base':base,**{k:evaluate(rows[1],a) for k,a in coeff.items()}}
    result=dict(fixed=summarize(values,'reference'))
    if label in test:
        b,pilot=load(label,slice(0,16))
        check,valid=load(label,slice(16,None))
        choices={k:choose(b,pilot,ids) for k,ids in axes.items()}
        values={'base':check,'reference':evaluate(valid[1],reference)}
        for k,c in choices.items():values[k]=apply_choice(c,check,valid)
        result.update(choices=choices,adaptive=summarize(values,'reference'))
    return result
def print_table(data):
    for s,x in data.items():
        print(s)
        for k in ('fixed','adaptive'):
            if k not in x:continue
            print(k,*['%s %+.2f±%.2f/%.2f%s'%(i,*v['base'],v['overlap'],(' d'+str(x['choices'][i]['duration']) if k=='adaptive' and i in axes else '')) for i,v in x[k].items() if i!='base'])
        print('vs M1',*[('%s %+.2f±%.2f'%(k,*x['fixed'][k]['vs_M1'])) for k in ('M2','M3','M4','bounded')])
def check(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k,v in a.items():check(v,b[k])
    elif isinstance(a,list) and a and isinstance(a[0],dict):
        assert len(a)==len(b)
        for row,ref in zip(a,b):check(row,ref)
    elif isinstance(a,str):assert a==b
    else:np.testing.assert_allclose(a,b,rtol=1e-7,atol=1e-7)
def save(name,d):
    import sys
    p=Path(name)
    if '--write' in sys.argv:p.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
    else:check(d,json.loads(p.read_text()))
if __name__=='__main__':
    d={s:run(s) for s in test+prior}
    save('transfer.json',d)
    print_table(d)
