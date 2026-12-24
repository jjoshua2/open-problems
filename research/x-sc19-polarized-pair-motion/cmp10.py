import sys, subprocess, numpy as np, jax
jax.config.update("jax_enable_x64", True)
rs='10'; d='states/packaged/theory_rs10'; sys.path.insert(0,d); import state
z=np.load(d+'/configs.npz'); q=dict(np.load(d+'/params.npz'))
s,l=map(np.array,state.build(dict(model="HEG3D",lattice="sc",params=dict(N=19,N_up=19,N_dn=0,rs=10.)))(q,z['x']))
o=subprocess.run(['engine/value','sc','19','0',rs,'47','47','10','10','6','0','states/theory/sc19_polarized_rs10.txt'],input="\n".join(" ".join("%.17g"%a for a in r/10.) for r in z['x']),capture_output=True,text=True).stdout.split()
o=np.array(o,float).reshape(-1,4)
dd=l-o[:,0]; dd-=np.median(dd)
for i in np.argsort(-np.abs(dd))[:6]: print(i, 'jax %.6f eng %.6f d %.4f'%(l[i],o[i,0],dd[i]), s[i], o[i,1], 'P %.4f eloc %.4f'%(o[i,3],o[i,2]))
print('count |d|>1e-6:', (np.abs(dd)>1e-6).sum())
