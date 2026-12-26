"""Compare the spin scan with the earlier occupied-product and complete-shell results."""
import csv,sys,statistics,math,collections
from pathlib import Path
from analyze import save

def load(path):
    with open(path,newline='') as f:return list(csv.DictReader(f))
def key(r):return (r['graph'],int(r['U']))
def run(root):
    rows=load('spin_scan.csv')
    assert len(rows)==273
    out=[]
    for tag in ('new','old_train','old_test','all'):
        part=[r for r in rows if tag=='all' or r['group']==tag]
        for kind in ('all','tied','closed'):
            r=[v for v in part if kind=='all' or (float(v['free_gap'])<1.e-8)==(kind=='tied')]
            if not r:continue
            def col(name):return [float(x[name]) for x in r]
            a=dict(group=tag,subset=kind,n=len(r),gain_count=sum(v>1.e-8 for v in col('gain')),
               matched_count=sum(abs(v)<1.e-10 for v in col('best')),mean_dimension_ratio=statistics.mean(col('dimension_multiplier')))
            for s in ['original','best','by_parent_error']:
                a[s+'_mean']=statistics.mean(col(s));a[s+'_median']=statistics.median(col(s))
            out.append(a)
            print(tag,kind,len(r),a['gain_count'],a['matched_count'],*[round(a[q+'_mean'],7) for q in ('original','best','by_parent_error')])
    save('spin_summary.csv',out)
    shell={key(r):r for r in load(root/'shell.csv')}
    front=[]
    for r in rows:
        if key(r) not in shell:continue
        f=shell[key(r)]
        def err(t):return (float(f[t])-float(f['exact']))/int(f['N'])
        front.append(dict(group=r['group'],graph=r['graph'],U=r['U'],single=float(r['original']),
            best_spin=float(r['best']),best_product=err('best_product_K2'),full_shell=err('sK2'),
            full_path=err('sPath'),best_of_both=min(float(r['best']),err('sK2')),shell_dim=int(f['sK2_rank'])))
    save('spin_vs_shell.csv',front)
    held=[r for r in front if r['group']=='old_test']
    assert len(held)==36
    for k in ('single','best_product','best_spin','full_shell','full_path','best_of_both'):
        print('old_test tied',k,'median',statistics.median(r[k] for r in held),'mean',statistics.mean(r[k] for r in held),
              'spin wins',sum(r[k]>r['best_spin']+1.e-8 for r in held),'losses',sum(r[k]+1.e-8<r['best_spin'] for r in held))

def exact():
    rows=[]
    for v in load('new_solutions.csv'):
        shape,bc,n,tp=v['graph'].split('_')
        if bc!='AA' or n!='2':continue
        x,y=map(int,shape.split('x'))
        a,b=math.cos(math.pi/x),math.cos(math.pi/y)
        E=4*(-2*(a+b)-4*float(tp)*a*b)
        err=float(v['exact'])-E
        assert abs(err)<1.e-10
        rows.append(dict(graph=v['graph'],U=v['U'],predicted_total=E,numerical_minus_predicted=err))
    assert len(rows)==18
    print('AA analytic tests',len(rows),'max abs error',max(abs(r['numerical_minus_predicted']) for r in rows))
    save('four_particle.csv',rows)
if __name__=='__main__':
    exact()
    run(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'hubbard-shell-sectors'/'data')
