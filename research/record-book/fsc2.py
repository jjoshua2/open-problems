"""Size formula, version 2, on every Gamma cell: E_N = e_bulk + smooth RPA shift + lam(rs,z) dT_N/rs^2.
lam = m/m*: 2D from Drummond & Needs 2013 (diffusion Monte Carlo), 3D paramagnetic from Azadi, Drummond & Foulkes 2021 (N=178) plus own runs at rs 30."""
import sys
import pickle,numpy as np
from lam import sm
T=pickle.load(open('data/heg_fsc.pkl','rb'))
def lam(dim,rs,z):
    r=np.sqrt(rs)
    if dim==3: l0=1+0.09*r; l1=1+0.10*r
    else:
        l0=np.interp(np.log(rs),np.log([0.1,1,5,10]),[1.01,1.047,0.96,0.97]); l1=1+0.155*rs**0.45
    return l0+(l1-l0)*z*z
for t in T:
    if t['N']>300: continue
    z=round(t['z'],4)
    try: t['sm']=sm(t['dim'],t['lat'],t['N'],z,t['rs'])
    except Exception as e: print('skip',t['id'],e); continue
    t['bulk']=1e6*(t['t']/t['rs']**2+t['x']/t['rs'])+t['c']; t['dT']=1e6*(t['T0']-t['t'])/t['rs']**2
    t['lam']=lam(t['dim'],t['rs'],z); t['rest2']=t['E']-t['bulk']-t['sm']-t['lam']*t['dT']
pickle.dump(T,open('data/heg_fsc2.pkl','wb'))
if __name__=='__main__':
    for d in (2,3):
        for rs in sorted({t['rs'] for t in T if t['dim']==d}):
            for z in sorted({round(t['z'],3) for t in T if t['dim']==d and t['rs']==rs}):
                L=[t for t in T if t['dim']==d and t['rs']==rs and round(t['z'],3)==z and 'rest2' in t and t['closed']]
                if len(L)<2: continue
                print('%dD rs %g z %.2f'%(d,rs,z))
                for t in sorted(L,key=lambda t:t['N']):
                    print('   N%-4d %-6s E %11.1f+-%-6.1f  smooth %9.1f  shell %8.1f   rest %8.1f   %s'%(t['N'],t['lat'][:6],t['E'],t['s'],t['sm'],t['lam']*t['dT'],t['rest2'],t['src'][:60]))
