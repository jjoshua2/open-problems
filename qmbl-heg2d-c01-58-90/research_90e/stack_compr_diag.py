"""Crowding diagnostics for the 90e stack compressed-start screen."""
import numpy as np, pickle, sys
L=np.sqrt(np.pi*90)*30
def st_(x):
    P=x.reshape(90,2)
    th=2*np.pi*P/L; R=np.sqrt(np.cos(th).mean(0)**2+np.sin(th).mean(0)**2); spread=1-R.mean()
    d=P[:,None]-P[None]; d=d-L*np.round(d/L); r=np.sqrt((d**2).sum(-1)); np.fill_diagonal(r,1e9)
    nn=np.sort(r.min(1))
    return nn[0], np.median(nn), (nn<5).sum(), (nn<10).sum(), (r<25).sum()/2, spread
S=np.load('/workspace/c01_58_90/walk90_all_base/samples.npz'); X=S['X']
print('reference old baseline walk block 26:', [round(float(v),3) for v in np.mean([st_(X[26,c]) for c in range(32)],0)], 'lp', round(float(S['lp'][26].mean()),2))
st=pickle.load(open(sys.argv[1] if len(sys.argv)>1 else 'w90_stack_compr/ckpt.pkl','rb'))
print('block min_nn median_nn n_elec_nn<5 n_elec_nn<10 npairs<25 periodic_spread | mean log|psi| stack | baseline')
for i in range(len(st['samples'])):
    if i%3 and i!=len(st['samples'])-1: continue
    v=np.mean([st_(x) for x in st['samples'][i]],0)
    print(i+1, [round(float(a),3) for a in v], round(float(st['lp_s'][i].mean()),1), round(float(st['lp_b'][i].mean()),1))
