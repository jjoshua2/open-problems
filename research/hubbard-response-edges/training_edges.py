"""Seven additional amplitude-only views of each 6x32 training edge. No local energies."""
import numpy as np
from sampler import State,load
from edges import hop
z=np.load('runs.npz')
st=State(load(32))
X=z['32_701_x_X']
rows=z['32_701_edge_rows']
y,m=hop(X[rows,np.arange(X.shape[1])],st.d['nn'],10701)
np.testing.assert_array_equal(m,z['32_701_edge_m'])
a=st.orbit(y,False)[...,:2]
np.testing.assert_allclose(a[...,0,:],z['32_701_edge_o'][...,0,:2],atol=1.e-8)
np.savez_compressed('training_edges',logs_and_signs=a)
