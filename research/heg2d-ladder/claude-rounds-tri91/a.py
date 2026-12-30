import sys,glob,numpy as np,os,json,jax
jax.config.update('jax_enable_x64',True)
which,N=sys.argv[1],int(sys.argv[2])
f=sorted(glob.glob('/home/claude/pm/r/37p40/score1.json.blocks/smp_*.npz'));st=512*128//N;x=np.concatenate([np.load(k)['x'] for k in f[::st]]);la=np.concatenate([np.load(k)['la'] for k in f[::st]])
if which=='rounds':
    sys.path.insert(0,'/home/claude/cr57/train');os.chdir('/home/claude/cr57/train')
    from train import *
    s,i,p=load('/home/claude/rl/w37p40/train.npz');E=Engine(i,p,'double');r=E.run(p,x,0);print([np.shape(k) for k in r]);e=E.energy(p,x)
    print([np.shape(k) for k in e]); sg,l,e=r[1],r[0],e[0]
else:
    sys.path.insert(0,'/home/claude/pm/bx/qmbl-heg2d-pair-motion/train');os.chdir(sys.path[0])
    from vmc import *
    s=dict(np.load('/home/claude/pm/r/37p40/train.npz',allow_pickle=True));c=make_cfg(**json.loads(str(s['cfg'])));p=dict(np.load('/home/claude/pm/r/37p40/params.npz'))
    E=Engine(c,p,'double');r=E.run(p,x/c.rs,0);print([np.shape(k) for k in r]);sg,l=r[1],r[0];e=E.energy(p,x/c.rs);e=e if not isinstance(e,tuple) else e[0]
print('la diff sd',np.std(l-la),'mean',np.mean(l-la),'E',e.mean()/37*1e6,e.std()/37*1e6)
np.savez(f'/home/claude/rl/sum/{which}.npz',l=l,sg=sg,e=e,la=la)
