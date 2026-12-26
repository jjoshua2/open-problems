"""Fresh amplitudes on connected rows, exercising the grouped evaluator."""
from validate import connected,parse
from sampler import load,State
from edges import signed
import numpy as np
from reference import instance
instance()
z=np.load('runs.npz')
d=load(32)
st=State(d)
X=np.concatenate([connected(z[f'32_{s}_x_X'][4,5],d)[0][:96] for s in [735,791]])
o=np.stack([st.shift(X,k,False) for k in (0,1)],axis=1)
l,s,_,_=signed(o)
np.savez('connected_ref.npz',x=parse(X),logpsi=l+1j*np.where(s<0,np.pi,0.))
print('fixture',len(X))
