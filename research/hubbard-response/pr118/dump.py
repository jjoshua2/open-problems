import sys,numpy as np,jax
jax.config.update("jax_enable_x64",True)
from flax import serialization
v=serialization.msgpack_restore(open('/home/claude/ext/ck118/hubbard96.msgpack','rb').read())
s=v['anchor']['stack']
np.savez('s118.npz',mean=v['anchor']['mean'],reference=v['anchor']['reference'],orbital=v['params']['orbital'],response=v['params']['response'],**s)
np.set_printoptions(precision=4,suppress=True,linewidth=170)
print(s['gate'],s['second'][:, :,0],s['third'][:,:,0],s['g_dh'],s['g_gutzwiller'],s['v_nn_shell'][:12],s['v_ss_shell'][:12],sep='\n')
F=v['anchor']['reference']; print('ref sym',abs(F-F.T).max(),'fr',abs(s['f_r']).max(), 'sv',np.linalg.svd(F)[1][::6])
sys.path.insert(0,'/home/claude/ext/scidis-discoveries/qmbl/code/wave6_stripe_6x16_u8'); import model
nn,sh,mod=model.geometry(); G=F+np.sum(s['f_r'][:,sh]*mod,0); 
P=np.arange(96).reshape(6,16); T=np.roll(P,1,0).ravel(); print('F(Tx)-F^T',abs(G[np.ix_(T,T)]-G.T).max(),abs(G).max(),'F-F^T',abs(G-G.T).max())
T2=np.roll(P,8,1).ravel(); print('T8y vs F^T',abs(G[np.ix_(T2,T2)]-G.T).max())
sv=np.linalg.svd(G)[1]; print('sv G',sv[[0,20,40,41,42,43,50,60,80,95]])
print('response norms',np.sqrt((v['params']['response']**2).sum(-1)))
