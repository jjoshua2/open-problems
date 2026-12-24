import sys,pickle,numpy as np
p=pickle.load(open(sys.argv[1],'rb'))['p'];o={}
def w(k,v):
    if isinstance(v,dict):[w(k+[a],b) for a,b in v.items()]
    elif isinstance(v,list):[w(k+[str(i)],b) for i,b in enumerate(v)]
    else:o['/'.join(k)]=np.asarray(v,np.float64)
w([],p);np.savez(sys.argv[2],**o)
