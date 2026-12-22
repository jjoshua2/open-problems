"""How much of departure from the endpoint log-density path comes from third order?"""
from bridge_wc import *
from math import comb,factorial
s=Path('competition/tilt.py').read_text()
s=s[s.index('def response'):s.index('def swaps')]
exec(s[:s.index('        return np.stack')]+'''        D=d-w@d
        coef=[np.zeros(5)]
        for m in range(1,7):
            val=(D**m*w)@(y-w@y)
            for j in range(1,m):
                val-=comb(m,j)*(w@(D**j))*coef[m-j]
            coef.append(val)
        terms=[mid((u-.5)**m-u*(.5**m-(-.5)**m))*coef[m]/factorial(m) for m in range(2,7)]
        assert abs(terms[0]-mid(.5*(u-.5)**2)*r).max()<1e-12
        return np.stack([mid(actual-inter),mid(inter-line),*terms,mid(inter-line)-sum(terms)])
'''+s[s.index('    return np.array([estimate'):])
if __name__=='__main__':
    for tag in ['base','swap']:
        z=(response(0,tag=='swap')+response(1,tag=='swap'))/2
        a=np.stack([z[0],z[1:].std(0)*np.sqrt(len(z)-2)],-1)
        info=dict(zip(['path','nonlinear','second','third','fourth','fifth','sixth','rest'],a))
        for k,j in [('path','path'),('nonlinear','nonlinear'),('second','cumulant')]:
            assert abs(info[k]-np.array(load('tilt'+tag)[j])).max()<1.e-10
        store('skew'+tag,info)
        print(tag,np.round(1e6*a[:,:,0],6),flush=True)
