"""Common-chain contrast against the original, accounting for covariance."""
from newwalk import *
g,c,o,s=init('14_90')
p=np.array(json.load(open(out/'residual_14_90.json'))['linearize'])
x=np.load(cache/'rw441000.npy')
y=np.load(cache/'local441000.npy')
K=5e5/g.n/g.r**2
L=[]
for a in chunks(x,1024):
    old=layer(g,old3(90),0,a)-layer(g,c,6,a)
    new=trial(g,a,p)
    L.append(np.stack([np.column_stack([old[:,0],K*(old[:,2:]**2).sum(1)]),
                       np.column_stack([new[:,0],K*(new[:,1:]**2).sum(1)])],1))
d=np.vstack(L).reshape(*y.shape,2,2)
Y=np.zeros((*y.shape,7));Y[:,:,5]=y;Y[:,:,0]=np.cos(x[:,:,0]*2*np.pi/g.L)
a=stats(g,Y,np.concatenate([np.zeros_like(d[:,:,:1]),d],2),['sixth','pr65','residual'])
a.pop('accept_min');a.pop('sampling_primary');a['rhat_energy_and_mode']=a.pop('rhat')
assert abs(a['all_energy'][2]-json.load(open(out/'confirm_14_90.json'))['all_energy'][5])<1e-6
print(a['gain'],a['se'],a['weights_ess'],a['start_z'],a['time_z'],flush=True)
save('compare65',a)
