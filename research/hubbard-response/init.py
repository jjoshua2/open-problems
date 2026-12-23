import sys,numpy as np,pbf
st,d=pbf.load(sys.argv[1]); z=np.load(sys.argv[2]); c=z['coef']; c=c.reshape(4,-1,128); assert not c[:,3:].any(); st.save(sys.argv[3],coef=c[:,:3].copy().ravel(),c0=float(z['c0']),taus=[.4],rmax=1,x=d['x'])
