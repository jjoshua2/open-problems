"""own2.py STATE.npz SAMPLES OUT.json SEED: own.py of qmbl-gas-rounds-spin (same moves, double precision), but saved after every pass so that it can go on after a stop"""
import sys; sys.path[:0]=['/home/claude/rounds/qmbl-gas-rounds-spin/train']
from train import *
f,M,out,seed=sys.argv[1],int(sys.argv[2]),sys.argv[3],int(sys.argv[4]); N,burn,moves=512,100,10; ck=out+'.ck.npz'
s,inst,p=load(f); E=Engine(inst,p,'double'); n=E.n; T0=time.time()
if os.path.exists(ck): z=np.load(ck); x,tau,e,k,used=z['x'],float(z['tau']),list(z['e']),int(z['k']),float(z['used'])
else: x,tau,e,k,used=np.resize(s['x'],(N,s['x'].shape[1])),float(s['tau']),[],0,0.
seedof=lambda k,j:int(np.random.default_rng([seed,k,j]).integers(2**62))
def save(): np.savez(ck+'.tmp.npz',x=x,tau=tau,e=np.array(e),k=k,used=used+time.time()-T0); os.replace(ck+'.tmp.npz',ck)
while len(e)*N<M:
    if k<burn//10: x,_,ac=E.sample(p,x,tau,10,seedof(k,0)); tau*=np.exp(ac-.6)
    else:
        x,_,ac=E.sample(p,x,tau,moves,seedof(k,0)); x,_,_=E.sample(p,x,tau/8,10,seedof(k,1),drift=0); e.append(E.energy(p,x)[0]/n*1e6)
        m=np.array(e).mean(0); print('%d samples %.2f +- %.2f, spread %.1f, acceptance %.2f, t %.0f'%(len(e)*N,m.mean(),m.std(ddof=1)/N**.5,np.std(e),ac,used+time.time()-T0),flush=True)
    k+=1; save()
e=np.array(e); m=e.mean(0); h=len(e)//2; r=dict(energy=m.mean(),error=m.std(ddof=1)/N**.5,spread=float(np.std(e)),samples=e.size,walkers=N,burn=burn,moves=moves,seed=seed,first_half=e[:h].mean(),second_half=e[h:].mean(),lowest=e.min(),highest=e.max(),seconds=used+time.time()-T0)
json.dump(r,open(out,'w'),indent=1); print('E %.2f +- %.2f uHa per electron, %d samples; halves %.2f and %.2f; lowest and highest %.0f %.0f'%(r['energy'],r['error'],e.size,r['first_half'],r['second_half'],e.min(),e.max()))
