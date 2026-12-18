from targets import *
from shells import features2
for item in sys.argv[1:]:
    g,y=dataset(item)
    c=np.array(json.load(open(root/f'checks/shells_{item}.json'))['coeff']['joint'])
    a=report(g,c,2,y,seed=241000,count=512)
    json.dump(a,open(root/f'checks/joint_{item}.json','w'),indent=1)
    print(item,np.round(a['energy'],3),np.round(a['rhat'],3),np.round(a['start'],3),a['accept'],flush=True)
