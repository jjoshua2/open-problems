from study_modes import *
def law(g):
    return .01*(g.L/(2*np.pi))**2
def check(item):
    stride=2 if item.startswith('74') else 6
    g,v,x,e,G,lib=old(item,1)
    h=x.shape[:2]
    X=x[:,1::stride]
    y=e.reshape(h)[:,1::stride].flatten()
    Y=G.reshape(*h,-1)[:,1::stride].reshape(-1,x.shape[2])
    c=v.copy();c[18]=law(g)
    r,t=evals(g,X,y,Y,v,[c],lib)
    z=report(X,y,r,t,['law'])['law']
    z.update(gamma=c[18],shape=X.shape)
    print(item,z,flush=True);save('law'+item,z)
if __name__=='__main__':
    for k in sys.argv[1:]:check(k)
