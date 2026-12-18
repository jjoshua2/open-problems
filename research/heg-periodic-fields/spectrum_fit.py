from wavelength import *
import json
def fit(r):
 g=Gas(14,r);y=np.load(f'../banks/14_{r}_direct.npy')[:12]
 h=shape(g,y[:,:,7:]);f=h[:,0];mu=f.mean()
 q=np.sum(h[:,1:]**2,axis=1)*5e5/14/r**2
 def score(a):
    z=np.tanh(a*(f-mu));w=np.exp(2*z)
    return np.average(y[:,:,5].ravel()+q*(a*(1-z*z))**2,weights=w)
 p=minimize_scalar(score,bounds=(-2,8),method='bounded')
 print(r,mu,p.x,score(0)-p.fun)
 return dict(center=mu,scale=p.x)
if __name__=='__main__':
 json.dump({r:fit(r) for r in (30,40,60,70,80,90)},open('spectrum.json','w'),indent=1)
