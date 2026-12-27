import sys, time, numpy as np, pair, second, dirac_build as D
name=sys.argv[1]; seed=int(sys.argv[2]); n=int(sys.argv[3]); C=int(sys.argv[4])
z=np.load(sys.argv[5]); tw=np.array(z['tw'], float); f=z['f']
inst,kind,size,cl=D.load(name); N=len(cl['coords'])
bonds=[(i,j) for i,j,_ in cl['nn']]
c=pair.Cell(N,bonds,1.0,np.ascontiguousarray(f))
nr=second.near(c,-1)
x=c.start(C, seed)
x,*_=c.run(x, pair.HOST, seed+3, 40, 1, 1, 0, mode=0)
t0=time.time()
x,o,a,_=second.run2(c,nr,x,tw,seed+9,30,n,2,1)
e=o[...,4]/N
m,se=pair.mean_se(e)
print(name,'seed',seed,'direct E/site %.6f +- %.6f'%(m,se),'acc',a.mean(),'var/N',e.var()*N,'t',round(time.time()-t0,1), 'tw', np.round(tw,4))
# tail
flat=e.ravel()
print('quantiles', np.quantile(flat,[0,0.001,0.01,0.5,0.99,0.999,1]))
