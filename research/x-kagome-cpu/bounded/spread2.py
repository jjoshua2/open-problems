import numpy as np, pair
c=pair.dirac(20,20)
z=np.load('../prior/second/host20.npz')
X=z['xs'].reshape(-1,1200).astype(np.int32)
o,r,e=c.probe(X, np.array([0.2,-514.632,504.78,2.0]))
E=o[:,2]
print('n',len(E),'mean',E.mean(),'std',E.std(),'min',E.min(),'max',E.max())
m=-514.6324179808835
for cc in (6,12,24,36,60):
    u=E-m
    print('c',cc,'mean |tanh-linear|', np.mean(np.abs(np.tanh(u/cc)-u/cc)), 'max |u|', np.max(np.abs(u)))
