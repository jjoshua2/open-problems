"""6x16 response coefficients for another stripe period: the place in the stripe is scaled, linear between classes. recl.py state-6x16.npz anchor out.npz"""
import sys,numpy as np,pbf,fast
a,d=pbf.load(sys.argv[1]); b,_=pbf.load(sys.argv[2]); A,B=fast.Resp(a,(.4,),1),fast.Resp(b,(.4,),1); print('classes',A.ncl,B.ncl,np.asarray(A.ycl)[:16],np.asarray(B.ycl)[:12]); c=d['coef'].reshape(A.ncl,-1); n=B.ncl
p=np.clip((np.arange(n)+.5)*A.ncl/n-.5,0,A.ncl-1); i=np.minimum(p.astype(int),A.ncl-2); w=(p-i)[:,None]; np.savez(sys.argv[3],coef=((1-w)*c[i]+w*c[i+1]).ravel())
