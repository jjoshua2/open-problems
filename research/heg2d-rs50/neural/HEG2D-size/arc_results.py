# SPDX-License-Identifier: Apache-2.0
"""Direct paired comparisons and registration decisions. No pooling."""
from arc_score import *
def read(name):return json.loads((root/(name+'.json')).read_text())
def evaluate(name):
    data=read(name+'_results')
    A=data['arms']
    G=data['gains']
    S=data['safety']
    checked=read(name+'_checks')
    assert max(checked['errors'])<1e-6 and max(checked['stress'].values())<0
    base=S['mode']<=1.05 and S['move']>0 and S['prop']['ok']
    z=np.load(root/(name+'_arms.npz'))
    decisions={}
    comparisons={}
    def test(tag,v,ok=True):decisions[tag]='reject' if not ok else ('pass' if v else 'miss')
    def paired(label,a,b):
        d=compare(z[a],z[b])
        d['admit']=bool(d['admit'] and base)
        comparisons[label]=d
        return d
    def require(key,g,f=lambda v:v>0):
        test(key,f(g['value'][0]),g['admit'])
    for j in locked(name)['pred']:
        if j=='16':continue
        for alt in ('line','chord','slope','previous','unchanged_pair'):
            if j=='20' and alt!='unchanged_pair':continue
            if j+'_'+alt in z:paired(j+'_vs_'+alt,j+'_'+alt,j+'_fit')
        if j not in ('20','24'):paired(j+'_vs24','24_fit',j+'_fit')
    if name=='fresh':
        for j in ['16','20','24']:
            for a in ('old','fit'):
                key=j+'_'+a
                test('ess_'+key,abs(A[key]['ess']-locked(name)['pred'][j][a]['ess'])<=.10)
        require('price',G['24_fit'],lambda v:abs(v-3.68)<=1.5)
        require('line_price',G['24_line'],lambda v:abs(v-3.09)<=1.5)
        for tag in ['24_fit','24_interaction','24_simple','vs16_20_fit','vs16_24_fit']:require(tag,G[tag])
    if name in ('far','bridge'):
        for tag in ['32_fit','vs16_32_fit']:require(tag,G[tag])
        require('vs_line',comparisons['32_vs_line'])
        if name=='far':
            for j in ['24','28']:
                require(j+'_net',G['vs16_'+j+'_fit'])
                require(j+'_closeness',comparisons[j+'_vs_previous'],lambda v:abs(v)<=1)
        for j,t in ([(28,.30),(32,.20)] if name=='far' else [(32,.35),(36,.20)]):
            test('ess_'+str(j),A[str(j)+'_fit']['ess']>t)
    if name=='balance':
        for t,a in [('16_old',.12),('24_fit',.15),('32_fit',.12)]:
            test('ess_'+t,abs(A[t]['ess']-locked(name)['ess'][t])<=a)
        for t in ('24_fit','32_fit','vs16_24_fit','vs16_32_fit'):require(t,G[t])
    if name=='dense':
        for tag in ['24_fit','vs16_24_fit']:require(tag,G[tag])
        test('ess16',A['16_old']['ess']>.40)
        test('ess24',A['24_fit']['ess']>.25)
        v=read('components')['gains']
        require('pair',v['pair'])
        require('full',v['full'],lambda a:a<0)
        require('weak',v['weak'])
        require('interaction',v['interaction'],lambda a:abs(a-150*(10/36)**(4/3))<=3)
        u=np.load(root/'components.npz')
        terms=['full','full_ang','weak','weak_ang']
        d=diag([u[t] for t in terms],{0:-1,1:1,2:1,3:-1})
        d['admit']=bool(base and valid(d) and all(describe(u[t])['ok'] for t in terms))
        comparisons['switch']=d
        assert base and max(read('pressure')['dense'].values())<0
    print(name,decisions)
    for label,d in comparisons.items():print(label,np.round(d['value'],3),d['admit'])
    return dict(decisions=decisions,paired=comparisons)
def study():return {n:evaluate(n) for n in ('fresh','far','dense','bridge','balance')}
if __name__=='__main__':save(root/'decisions.json',study())
