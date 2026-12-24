"""mix.py BASE_PARAMS.npz WALKERS.npz PAIR.npz OUT.npz SCALE : the trained repeated-backflow state of a cell plus the pair terms of a carried start, times SCALE"""
import sys, json, numpy as np
b=np.load(sys.argv[1],allow_pickle=True);w=np.load(sys.argv[2],allow_pickle=True);a=np.load(sys.argv[3],allow_pickle=True);z=float(sys.argv[5])
q={('p_'+k if not k.startswith('p_') else k):b[k] for k in b.files if k!='cfg'}
cfg=json.loads(str(w['cfg']));K=cfg['K'];o={'cfg':json.dumps(cfg),'x':w['x'],**q}
if 'p_avg_' in a.files: pass
src={k:a[k] for k in a.files if k.startswith('p_')}
for k in ('f0','f2','e0','e2'):
    v=np.zeros(K);s=src['p_'+k];m=min(K,len(s));v[:m]=s[:m];o['p_'+k]=v*z
o['p_cq']=src['p_cq']*z;o['p_cl']=src['p_cl']*0.
o['p_sw']=np.zeros(6);o['p_swb']=np.zeros(6)
np.savez(sys.argv[4],**o)
