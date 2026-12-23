"""Long run of one PR state in saved segments, for settled chains and a settled energy.
python pr_long.py N SEED CHAINS BURN SEGMENTS COUNT THIN     (fresh starts, plain |psi|^2, no guide)
"""
from pr import *
def main(n,seed,chains,burn,segments,count,thin):
    c=PR(n);x=c.start(seed,chains,200);rec=[];t=time.time()
    for k in range(segments):
        x,r,st=c.sample(seed+10+k,x,burn if k==0 else 0,count,thin,0.);rec.append(r)
        a=np.concatenate(rec,1);np.savez(bank/f'prlong{n}_{seed}.npz',rec=a,x=x)
        q=a[...,3];tr=a[...,5];E=a[...,4]-c.K*tr;h=E.shape[1]//2
        d=dict(shape=E.shape,burn=burn,thin=thin,energy=se(E),gap=se(-c.K*(tr+q)),halves=[se(E[:,:h]),se(E[:,h:])],
            starts=[se(E[::2]),se(E[1::2])],rhat_log=rh(a[...,0]),rhat_energy=rh(E),log_halves=[se(a[:,:h,0]),se(a[:,h:,0])],
            log_starts=[se(a[::2,:,0]),se(a[1::2,:,0])],accept=st.mean(0).tolist(),residual=float(a[...,6].max()),detsign=float(a[...,7].min()))
        save(f'prlong{n}_{seed}',d);print(round(time.time()-t),d,flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
