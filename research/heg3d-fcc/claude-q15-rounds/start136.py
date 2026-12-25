import numpy as np,json,sys
R=sys.argv[1]; q=np.load(f'/home/claude/q15/runs/h136_{R}.npz'); p=np.load(f'/home/claude/rounds/qmbl-gas-rounds-spin/states/fcc_136_P_85_51_{R}/params.npz')
inst=open(f'/home/claude/qmbl/data/HEG3D/fcc_136_P_85_51_{R}.json').read(); np.savez(f'c136_{R}.npz',instance=inst,x=np.asarray(q['X'],float),tau=0.001*float(R)**2,**{'p_'+k:p[k] for k in p})
