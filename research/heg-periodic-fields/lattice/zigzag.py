"""Equal first-shell spin counts on the same lattice, with a different minority-pair angle."""
from translate import *
def zig(r,order='zigzag'):
    s=System(2,r);p=get(s);s.kind=order
    key=np.rint(s.x@np.linalg.inv(s.L)*8).astype(int)
    idx=np.argsort((key[:,0]+(key[:,1]//2 if order=="zigzag" else key[:,1]//4 if order=="block" else (key[:,1]%4==3)))%2,kind='stable')
    s.site=s.x=s.x[idx].copy()
    s.B=s.B.reshape(64,2,-1)[idx].reshape(128,-1)
    s.tag=order+'64_'+str(r)
    return s,p
def run(r,order='zigzag'):
    s,p=zig(r,order);seed=(53000000 if order=='zigzag' else 67000000 if order=="block" else 63100000)+r*1000
    rows=[]
    for j in range(5):
        if j<4:y=s.draw(p,seed+j*100)
        else:y=s.draw(p,seed+j*100,20,2400,768,6)
        row=dict(seed=seed+j*100,params=p.tolist(),stats=desc(y),peaks=s.peaks(y))
        if j<4:p,row['fit']=s.update(p,y,.55)
        else:
            np.save(cache/s.tag,y)
            row['projection']=proj(s,p,y,seed+500)
        print(s.tag,j,row['stats']['E'],row['stats']['groups'],row['stats']['time'],row.get('projection'),flush=True)
        rows.append(row);(dest/(s.tag+'.json')).write_text(json.dumps(rows,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:
        order=next((x for x in ['half','block'] if tag.startswith(x)),'zigzag')
        run(int(tag.removeprefix(order)),order)
