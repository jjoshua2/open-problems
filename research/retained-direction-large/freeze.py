"""Reconstruct the half-step state and the stateless C host from the frozen fit."""
import json
from pathlib import Path
import numpy as np

def make(n):
    root=Path('candidate'+str(n))
    root.mkdir(exist_ok=True)
    fit=json.loads(Path('fit-'+str(n)+'.json').read_text())
    c=.5*np.asarray(fit['fits']['history'][-1]['coef'])
    c[0]+=.5
    z=dict(np.load('sp/'+str(n)+'.npz'))
    b=np.load(f'sp/{n}-14901.npz')['bonds']
    K=z['K']
    T=np.zeros_like(K)
    i,j=b.T
    T[i,j]=T[j,i]=c[2:-1][fit['train']['group']]*K[i,j]
    assert np.count_nonzero(K)==2*len(i) and np.all(T==T.T)
    assert np.all(K==K.T) and not np.diag(K).any()
    mix=c[[0,1,-1]]
    np.savez(root/'weights.npz',**z,T=T,mix=mix)
    i,j=np.nonzero(np.triu(K))
    with open(root/'state.dat','wb') as f:
        np.asarray([n,len(i)],'<i4').tofile(f)
        np.array([z[k] for k in ('t','m','s','w')],'<f8').tofile(f)
        for a,t in [(i,'<i4'),(j,'<i4'),(K[i,j],'<f8'),(z['f'],'<f8'),(mix,'<f8'),(T[i,j],'<f8')]:
            np.asarray(a,t).tofile(f)
    s=Path('sp/transferred.py').read_text()
    s=s.replace('Signed quadratic in H','Bond response plus signed quadratic in H').replace('        odd = odd + (F < 0)','''        T, mix = p["T"], p["mix"]
        response = -.5*jnp.sum(T[dn][:,up]*P) + .125 * xf @ (T @ xf)
        F = mix[0]*F + mix[1] + response + mix[2]*(v+u*u)
        odd = odd + (F < 0)''')
    assert 'response =' in s
    if n==96:
        s=s.replace('> 1.e6','> 1.e3').replace('2*s[-1]', '12*s[-1]')
    (root/'model.py').write_text(s)
    s=Path('full/host.cpp').read_text().replace('../mix.cpp','../sp/mix.cpp')
    s=s.replace('double coeff[4],','double response_mix[3],terms[192],coeff[4],')
    s=s.replace('&&read(pairing,n*n)&&','&&read(pairing,n*n)&&read(response_mix,3)&&read(terms,bonds)&&')
    s=s.replace('double F=1-p.t*U+p.s*V;', '''double F=response_mix[0]*(1-p.t*U+p.s*V)+response_mix[1]+response_mix[2]*V;
            for(int k=0;k<bonds;k++){
                int i=left_[k],j=right_[k];
                double z=.25;
                if(s.spin[i]!=s.spin[j]){
                    if(s.spin[i]<0) std::swap(i,j);
                    z=-.25+.5*s.ratio(i,j);
                }
                F+=terms[k]*z;
            }''')
    assert 'read(terms' in s and 'F+=terms' in s
    if n==96:
        # Apply affine recovery earlier on configurations with large cancelling bond terms.
        (root/'node.hpp').write_text(Path('sp/node.hpp').read_text().replace('> 1.e6','> 1.e3').replace('2./mag','12./mag'))
        (root/'mix.cpp').write_text(Path('sp/mix.cpp').read_text())
        s=s.replace('../sp/mix.cpp','mix.cpp')
    (root/'host.cpp').write_text(s)
if __name__=='__main__':
    import sys
    make(int(sys.argv[1]))
