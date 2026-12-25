import sys,time,copy,pickle; sys.argv=['x']; from squeeze import *; import torch; torch.set_num_threads(4); t0=time.time(); say=lambda *a: print(*a,f'{time.time()-t0:.1f}s',flush=True)
S=pickle.load(open('h8c_state.pkl','rb'))[0]; Z,F,p,c=pickle.load(open('h8c_field.pkl','rb')); n=S.W; setfield(S,F); say('state in the fine field %.7f'%(S.energy()/n),S.size(),F.count[7])
T=copy.deepcopy(S); T.truncate(200); setfield(T,F); say('cut to 200: %.7f'%(T.energy()/n)); [T.sweep() for _ in range(3)]; e0=T.energy()/n; say('three sweeps %.7f'%e0)
for tol in (1.5e-3,7e-4,3.5e-4):
    G=squeeze(T,F,tol); Q=copy.deepcopy(T); setfield(Q,G); a=Q.energy()/n; [Q.sweep() for _ in range(6)]; b=Q.energy()/n; setfield(Q,F); say(tol,'channels',[sum(q.values()) for q in G.count],'energy %.7f, after six sweeps %.7f, then in the fine field %.7f (gain %.1e)'%(a,b,Q.energy()/n,Q.energy()/n-e0)); pickle.dump((T,G,p,c),open(f'h8_sq_{tol}.pkl','wb'))
Q=copy.deepcopy(T); [Q.sweep() for _ in range(6)]; say('six sweeps in the fine field: %.7f (gain %.1e)'%(Q.energy()/n,Q.energy()/n-e0))
