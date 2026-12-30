import numpy as np,sys; sys.path.insert(0,'.'); from Dv import D
np.set_printoptions(linewidth=200,suppress=True,precision=1)
z=np.load('/home/claude/q15/runs/v_274_40_s1.json.ck.npz'); c=z['s_c']; e=z['s_e']; T=len(c); d=np.array([D(c[k,:,0],137,274,40) for k in range(T)])
print('D per 4,096 samples',d.mean(1),'+- %.1f'%(d.std()/128**.5)); eb=e.mean(2)
print('spread %.1f'%d.std(),'lag corr',[round(np.corrcoef(d[:-k].ravel(),d[k:].ravel())[0,1],2) for k in (1,2,4,8)],'chain energy vs chain D %.2f'%np.corrcoef(eb.mean(0),d.mean(0))[0,1]); m=d.mean(0); print('chain mean D, sorted',np.sort(m)[::9]); print('energy per block',eb.mean(1)/e.mean()*1.0)
