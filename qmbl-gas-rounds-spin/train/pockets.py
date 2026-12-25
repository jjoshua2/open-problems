import sys; sys.path.insert(0,'.'); from train import *
s,i,p=load(sys.argv[1]); x=s['x']; E=Engine(i,p,'double'); n=E.n; e,_,_,l,g=E.energy(p,x); e=e/n*1e6; m=np.median(e); w=10*np.median(abs(e-m)); o=np.where(abs(e-m)>=w)[0]
print('all %.2f +- %.2f med %.2f kept %.2f, off %d'%(e.mean(),e.std()/len(e)**.5,m,e[abs(e-m)<w].mean(),len(o)))
L=E.cell.box*E.rs; y=x.reshape(len(x),n,3); up=np.arange(n)<E.nup if hasattr(E,'nup') else np.arange(n)<i['params']['N_up']
lp=E.run(p,x,0)[0]; print('lnpsi mean %.1f sd %.1f'%(lp.mean(),lp.std()))
def near(y):
    d=y[:,None]-y[None]; d-=L*np.round(d/L)
    d=np.sqrt((d**2).sum(-1))/E.rs+9*np.eye(n); return d
for k in o[:14]:
    d=near(y[k]); a,b=np.unravel_index(d.argmin(),d.shape); print(k,'e %.0f lnpsi %+.1f nearest %.2f %s next %s'%(e[k],lp[k]-lp.mean(),d.min(),'same' if up[a]==up[b] else 'opp',np.sort(d[a])[:4].round(2)))
print('nearest in others',np.mean([near(y[k]).min() for k in range(60) if k not in o]).round(2), np.min([near(y[k]).min() for k in range(60) if k not in o]).round(2))
