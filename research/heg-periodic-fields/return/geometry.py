"""Does sixth-order geometry help at a fixed 2D model and fitting budget?"""
from confirm import *

def run(item):
    g,y=dataset(item)
    small=isinstance(g,Gas)
    y=(np.load('../banks/'+item+'_fresh.npy') if small else np.load('../banks/bigcheck'+item+'.npy'))
    arms_by_order=[]
    record=json.load(open(root/f'screen/{item}.json'))
    for order in (2,6):
        C=np.array([record[str(order)]['models'][k] for k in ('pair','vec','all')]).T
        arms_by_order.append(arms(g,y,order,C,1.5))
    d=np.concatenate([np.zeros_like(arms_by_order[0][:,:,:1])]+arms_by_order,axis=2)
    a=stats(g,y,d,['base','pair2','vec2','all2','pair6','vec6','all6'])
    b=a['by_trial']
    print(item,[(round(b[k+'6'][k+'2']['gain'],3),round(b[k+'6'][k+'2']['se'],3)) for k in ('pair','vec','all')],flush=True)
    json.dump(a,open(root/f'checks/geometry_{item}.json','w'),indent=1)
if __name__=='__main__':
    for item in list(frozen)+[f'{n}_{r}' for n,r in paths]:run(item)
