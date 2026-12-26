"""Independent random-start reference solves, and analysis of the frozen trial table."""
import csv,sys
import numpy as np
from collections import defaultdict
from analyze import save
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'hubbard-shell-sectors'))
from blocks import graphs,U_LIST,Model

def references():
    rows=[]
    for k,g in enumerate(graphs()):
        m=Model(g)
        for u in U_LIST:
            w,v,err=m.solve(u,seed=80731+k*100+u,k=2)
            rows.append(dict(graph=g.label(),U=u,dimension=len(m.d),E=w[0],second=w[1],residual=err))
        save('block_ed.csv',rows)
        print(g.label(),max(r['residual'] for r in rows),flush=True)

def read(path):
    with open(path,newline='') as f:return list(csv.DictReader(f))

def score():
    rows=[]
    ref=read('block_ed.csv')
    trials=defaultdict(list)
    for t in read('block_trials.csv'):
        trials[t['graph'],int(t['U'])].append(t)
    assert len(ref)==len(trials)==160
    for r in ref:
        graph=r['graph'];u=int(r['U']);s=trials[graph,u]
        N=int(s[0]['sites']);E=float(r['E'])
        assert len(s)==int(graph.split('_')[2])+1 and float(r['residual'])<5.e-8
        info=dict(graph=graph,U=u,N=N,reference=E)
        for name,key,subset in [('nested','K2',s),('balanced','E2',[t for t in s if int(t['balanced'])]),
                               ('all0','E0',s),('all1','E1',s),('all2','E2',s),('all3','E3',s)]:
            t=min(subset,key=lambda z:float(z[key]))
            info[name]=(float(t[key])-E)/N
            info[name+'_S']=int(t['S'])
            if name.startswith('all'):
                info[name+'_res']=float(t['res'+key[-1]])
                info[name+'_rank']=sum(int(z['r'+key[-1]]) for z in s)
            assert info[name]>-1.e-8,(r,name,info[name])
        assert info['all2']<=min(info['balanced'],info['nested'])+1.e-8
        rows.append(info)
    save('block_errors.csv',rows)
    for key in ['nested','balanced','all0','all1','all2','all3']:
        e=np.array([r[key] for r in rows])
        worst=rows[e.argmax()]
        print(key,'mean, median, max, worst',e.mean(),np.median(e),e.max(),worst['graph'],worst['U'])
    for a,b in [('nested','all2'),('balanced','all2'),('all2','all3')]:
        v=np.array([r[a]-r[b] for r in rows])
        print(a,b,'wins > 1e-8/site',sum(v>1.e-8),'largest',v.max())
    print('median ranks',*[np.median([r[k+'_rank'] for r in rows]) for k in ('all0','all1','all2','all3')])
if __name__=='__main__':
    if '--solve' in sys.argv:references()
    score()
