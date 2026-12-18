"""A fresh base bank for larger cells, unused by the development fit."""
from largecell import *
for item in sys.argv[1:]:
    g=Large(*map(int,item.split('_')))
    t=time.time()
    y=g.draw(seed=181000,count=768,burn=1000)
    np.save('../banks/bigcheck'+item,y)
    print(item,round(time.time()-t,1),y[:,-1,6].min(),rhat(y[:,:,5]),rhat(y[:,:,0]),flush=True)
