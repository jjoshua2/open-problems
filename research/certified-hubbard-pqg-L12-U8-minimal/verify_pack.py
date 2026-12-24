"""Bit-exact identity of all dyadic integer arrays entering exact checker."""
import sys, numpy as np
from pack_exact_witness import q
a=np.load(sys.argv[1],allow_pickle=False);b=np.load(sys.argv[2],allow_pickle=False)
for k in ['X','mu']+[f'F{i}' for i in range(4)]:
 for c in (['real','imag'] if k.startswith('F') else ['real']):
  x=q(getattr(a[k],c));y=q(getattr(b[k],c));assert np.array_equal(x,y),(k,c)
  print(k,c,x.shape,'identical exact integer checker input')
