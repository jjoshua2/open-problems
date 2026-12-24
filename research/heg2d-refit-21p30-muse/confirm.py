import numpy as np, time, model as M, entrant as EN
d=np.load('round5-next.npz'); theta,X0=d['theta'],d['X']
# fresh candidate confirmation, uniform starts
import os
if os.path.exists('confirm-bank.npz'):
    _d=np.load('confirm-bank.npz'); bank,X=_d['bank'],_d['X']; print('reuse confirm bank',bank.shape,flush=True)
else:
    bank,X=M.sample(theta,nchains=192,burn=150,record=64,thin=1,eps=1.6,nstep=8,seed=777)
    np.savez('confirm-bank.npz',bank=bank,X=X,theta=theta)
E,K,Lg=M.energies(theta,bank,chunk=24)
m,se,sd,cm=M.chain_stats(E)
h=E.shape[1]//2; halves=[E[:,:h].mean()*1e6,E[:,h:].mean()*1e6]
print(f'CONFIRM candidate E {m*1e6:.2f} +- {se*1e6:.2f} sd {sd*1e6:.1f} kin {K.mean()*1e6:.1f} logabs {Lg.mean():.2f} halves {halves} chainmin {cm.min()*1e6:.1f} chainmax {cm.max()*1e6:.1f}',flush=True)
np.savez('confirm.npz',bank=bank,X=X,E=E,K=K,Lg=Lg,theta=theta)
# paired reverse: entrant on candidate configs (stride subset 4608 = 96 chains x48 equivalent)
idx=np.linspace(0,bank.reshape(-1,42).shape[0]-1,4608).astype(int)
Xs=bank.reshape(-1,42)[idx]; bank_s=Xs.reshape(96,48,42)
Ee,Ke,Lge=EN.energies(bank_s,chunk=16)
me,see,sde,cme=M.chain_stats(Ee)
print(f'entrant eloc on candidate configs (unweighted) {me*1e6:.2f} +- {see*1e6:.2f}',flush=True)
# reweight candidate-sampled -> entrant energy
lgc=Lg.ravel()[idx]; lge=Lge.ravel()
w=np.exp(2*(lge-lgc)); ess=(w.sum()**2)/(len(w)*np.sum(w**2)); w=w/w.mean()
Eent_rew=np.sum(w*Ee.ravel())/np.sum(w)
# candidate energy on same subset
Ec_sub=E.ravel()[idx]
print(f'paired reverse: entrant reweighted {Eent_rew*1e6:.2f} candidate subset {Ec_sub.mean()*1e6:.2f} gain {(Eent_rew-Ec_sub.mean())*1e6:.2f} ESS {ess:.3f}',flush=True)
np.savez('paired-reverse.npz',idx=idx,Ee=Ee,Lge=Lge,Ec_sub=Ec_sub,lgc=lgc)
# paired forward: sample entrant, candidate on entrant configs
bank_e,Xe=EN.sample(nchains=96,burn=120,record=48,seed=778)
np.savez('entrant-bank.npz',bank=bank_e,X=Xe)
Ee2,Ke2,Lge2=EN.energies(bank_e,chunk=16)
me2,see2,sd2,cm2=M.chain_stats(Ee2)
print(f'ENTRANT direct E {me2*1e6:.2f} +- {see2*1e6:.2f} sd {sd2*1e6:.1f} kin {Ke2.mean()*1e6:.1f} logabs {Lge2.mean():.2f}',flush=True)
Ec2,Kc2,Lgc2=M.energies(theta,bank_e,chunk=24)
w=np.exp(2*(Lgc2.ravel()-Lge2.ravel())); ess=(w.sum()**2)/(len(w)*np.sum(w**2)); w=w/w.mean()
Ecand_rew=np.sum(w*Ec2.ravel())/np.sum(w)
print(f'paired forward: candidate reweighted {Ecand_rew*1e6:.2f} entrant direct {me2*1e6:.2f} gain {(me2-Ecand_rew)*1e6:.2f} ESS {ess:.3f}',flush=True)
np.savez('paired-forward.npz',bank=bank_e,Ee=Ee2,Lge=Lge2,Ec=Ec2,Lgc=Lgc2,theta=theta)
