import numpy as np,pbf,sys
st,d=pbf.load(sys.argv[1]); z=1.0
st.save(sys.argv[2],coef=d['coef'],c0=d['c0'],taus=[.4],rmax=1,x=d['x'])
