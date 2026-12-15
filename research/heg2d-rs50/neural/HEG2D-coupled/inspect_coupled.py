# SPDX-License-Identifier: Apache-2.0
"""Small, stratified local-energy checks. Do not use for model ranking."""
from diagnostic_coupled import *
def inspect():
    local={}
    for s in fresh:
        x=np.load(root/f'physical{s}.npy')
        z=np.load(root/f'local{s}.npy')
        np.testing.assert_array_equal(z[::2,0],x[:,0])
        z=z[::2]
        a=np.exp(x[:,2]-x[:,2].max());a/=a.sum()
        frozen=read('compressed',s)['motion'].reshape(9600,2)[x[:,0].astype(int)]
        np.testing.assert_allclose(frozen,x[:,2:4],rtol=0,atol=1.e-9)
        assert x[:,-1].max()<1.e-6 and z[:,-1].max()<1.e-6
        results=[]
        for tag,values,w in [('base',z[:,1],np.ones(len(z))/len(z)),('motion',x[:,1],a)]:
            m=w@values
            influence=(w*(values-m)).reshape(24,2).sum(1)
            results.append([float(m),float(influence.std(ddof=1)*np.sqrt(24))])
        diff=x[:,1]-a@x[:,1]
        v=(a*diff-(z[:,1]-z[:,1].mean())/len(z)).reshape(24,2).sum(1)
        delta=results[1][0]-results[0][0]
        loo=np.array([(np.delete(x[:,1].reshape(24,2),i,0)*np.delete(a.reshape(24,2),i,0)).sum()/np.delete(a.reshape(24,2),i,0).sum()-np.delete(z[:,1].reshape(24,2),i,0).mean() for i in range(24)])
        results.append([delta,float(max(v.std(ddof=1)*np.sqrt(24),23*loo.std(ddof=1)/np.sqrt(24)))])
        print(s,np.array(results).round(3))
        local[s]=dict(base=results[0],motion=results[1],change=results[2],maxerr=float(x[:,-1].max()))
    for k in ['base','motion','change']:print(k,group([r[k] for r in local.values()]))
    ref=np.load(root/f'local{fresh[0]}.npy')[0,1]
    inverse=float((root/'local.log').read_text().splitlines()[0].split()[2])
    assert abs(ref-inverse)<1.e-6
    print('forward vs inverse in microhartrees',abs(ref-inverse))
if __name__=='__main__':inspect()
