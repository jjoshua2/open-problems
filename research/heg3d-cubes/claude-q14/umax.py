import numpy as np,heg,export,glob
x=np.linspace(0,1,2001)
for f in sorted(glob.glob('runs/c[12]*.npz')):
    if 'tmp' in f: continue
    n,rs=f[6:-4].split('_'); n=int(n); g=heg.Gas(n,float(rs)); g.noslope(); z=np.load(f); c=g.set(z['avg']); r=[]
    for k in ('up','ua'): u=(x-1)**3*np.polyval(c[g.sl[k]][::-1],x); r.append((u.max().round(4),x[u.argmax()].round(2),u.min().round(2)))
    print(f,'max u same, opp (at x), min',r,'pc max',c[g.sl['pc']].max().round(5),'ps',c[g.sl['ps']].round(4)[:4],'eta0',c[g.sl['ep']][0].round(3))
