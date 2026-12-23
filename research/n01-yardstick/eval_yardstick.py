"""N-01: frozen iter2 BCC54 singlet state (scaled coords) at rs=50,90,100.
Wavefunction in scaled coordinates x=R/rs is rs-independent, so the iter2
direct bank (sampled from |Psi|^2) is an exact direct sample at every rs.
Only E_loc changes: E(rs)=1e6/rs^2*(-0.5*lap + rs*ewald)/N.
We recover lap per config from E90 and ewald, then evaluate E(rs).
Translation gain: potential is translation-invariant, kinetic scales
1/rs^2, so gain(rs)=gain(90)*(90/rs)^2 for the same state/bank.
"""
import numpy as np, json, time
import vm2_base as vm
from state import load_params, DensityFast, N
from fast_eloc import eloc_fast

theta,b,shape,dvec = load_params('iter2')
dens = DensityFast(dvec)
per_chain=200
rows=[]
t0=time.time()
for c in range(20):
    d=np.load(f'../qmbl-pencil-iter2/chain_iter2_{c}.npz')
    cfgs=d['configs'][::max(1,len(d['configs'])//per_chain)][:per_chain]
    E90=[]; EW=[]
    for X in cfgs:
        E,_,_,_,_=eloc_fast(X,theta,b,shape,dens)
        E90.append(E); EW.append(vm.ewald(X))
    rows.append((np.array(E90),np.array(EW)))
    print(c, np.mean(E90), f'{time.time()-t0:.0f}s', flush=True)
np.savez('bank_components.npz',
         E90=np.stack([r[0] for r in rows]), EW=np.stack([r[1] for r in rows]))

def energy(rs,E90,EW):
    # E90 = 1e6/8100*(-0.5 lap+90 ew)/N  => -0.5 lap = E90*N*8100/1e6-90ew
    kin = E90*N*8100/1e6 - 90*EW   # = -0.5 lap (scaled)
    return 1e6/rs**2*(kin+rs*EW)/N, 1e6/rs**2*kin/N, 1e6/rs**2*rs*EW/N

out={}
gain90=5.281; gain90_se=0.016
pub={50:(-14501.5,0.1),100:(-7692.03,0.05)}
for rs in (50,90,100):
    chain_means=[]; kin_m=[]; pot_m=[]
    for E90,EW in rows:
        E,K,P=energy(rs,E90,EW); chain_means.append(E.mean()); kin_m.append(K.mean()); pot_m.append(P.mean())
    cm=np.array(chain_means); mean=cm.mean()
    # delete-chain jackknife
    jk=np.array([np.delete(cm,i).mean() for i in range(len(cm))])
    se=np.sqrt((len(cm)-1)*np.sum((jk-jk.mean())**2))
    gain=gain90*(90/rs)**2; gse=gain90_se*(90/rs)**2
    etrans=mean-gain; etse=np.sqrt(se**2+gse**2)
    rec=dict(rs=rs,pinned=float(mean),pinned_se=float(se),
             kin=float(np.mean(kin_m)),pot=float(np.mean(pot_m)),
             trans_gain=float(gain),E_trans=float(etrans),E_trans_se=float(etse),
             chain_means=cm.tolist())
    if rs in pub:
        rec['published']=pub[rs][0]; rec['gap_vs_published']=float(etrans-pub[rs][0])
        rec['gap_se']=float(np.sqrt(etse**2+pub[rs][1]**2))
    out[str(rs)]=rec
    print(rs, rec)
json.dump(out,open('results.json','w'),indent=1)
