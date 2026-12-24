import env, sys, time
import tri_build, compete
env.fix()
import largecell, inspect
src=inspect.getsource(largecell.run)
i=src.index('    start=time.time();Y=ev(x,seed)')
src=src[:i]+"    t=time.time();Y=ev(x,seed);print('TIME',name,j,time.time()-t,Y.shape,desc(Y)['E'],flush=True);return\n"
ns=vars(largecell); exec(src,ns)
for name,j in [('PM',0),('WCfm',0),('PM',1)]:
    ns['run'](name,j,777+j,count=30,burn=200,ch=4)
