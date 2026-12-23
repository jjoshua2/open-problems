import pickle, numpy as np, sys, glob
edges=[0,1500,2600,3600,5200,8000,12000,16000,20000,26000,32000,38000,43600]
for f in sorted(glob.glob('runs/t30_*.ckpt.pkl')):
    try: S=pickle.load(open(f,'rb'))
    except Exception as e: print(f,e); continue
    rec=np.asarray(S['rec']); tau=30
    E=rec[:,:,0]; R=E.shape[1]
    row=f.split('/')[-1][:16].ljust(17)+f'j={S["j"]:5d} '
    for i in range(len(edges)-1):
        a=edges[i]//tau; b=min(edges[i+1]//tau,len(E))
        if a>=len(E): break
        m=E[a:b].mean(0); row+=f'{m.mean():9.2f}+-{m.std(ddof=1)/np.sqrt(R):4.2f} '
    print(row)
