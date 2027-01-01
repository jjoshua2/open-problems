"""From the experiment root, regenerate derived CSV and test published controls."""
from pathlib import Path
import numpy as np,csv,re
def save(path,fields,rows):
    with open(path,'w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)
def spin():
    rows=[]
    for n,file in [(16,'spin40'),(18,'spin33'),(20,'spin42'),(26,'response')]:
        lines=Path('spin/'+file+'.log').read_text().splitlines()
        if n==26:
            other=np.concatenate([np.loadtxt('spin/other%d.log'%p) for p in [0,1]])
            sec=np.loadtxt('spin/sectors.log')
            assert max(other[:,5])<3e-7 and len(other)==36 and len(sec)==12
            assert sum(len(np.unique([k%26,-k%26,(5*k)%26,(-5*k)%26])) for k in [0,1,2,3,4,7,8,13])==26
            otherdim=sum(row[2]*4 for row in other if row[3]==.4)
            # Real sector dimensions via raw stabilizer mask when the cache exists.
            if Path('/tmp/o26.bin').exists():
                masks=np.fromfile('/tmp/o26.bin',np.int32).reshape(-1,108)[:,2]
                assert otherdim+np.bitwise_count(masks).sum()==10400600
        else:lines=lines[1:]
        for i,j in enumerate([.4,.5,.6]):
            if n==26:
                m,b,r=lines[3*i:3*i+3]
                e,gap=map(float,m.split()[1:3]);gap-=e
                assert other[other[:,3]==j,4].min()>e+gap
                fm,fb=[float(v.split('first ')[1].split()[0]) for v in (m,b)]
            else:
                E,m,b,r=lines[4*i:4*i+4]
                e,l=map(float,E.split('[')[1].split(',')[:2]);gap=l-e
                fm,fb=[float(v.split('fraction ')[1].split()[0]) for v in (m,b)]
            M,D=[float(v.split('chi ')[1].split()[0]) for v in (m,b)]
            ratio=D/M
            if not i:base=ratio
            assert abs(float(r.split()[1])/ratio-1)<1e-9
            rows.append([n,j,e,gap,M,D,ratio,ratio/base,fm,fb])
    assert len(rows)==12
    for i,loM,hiM,loD,hiD in [(0,3.048926570498397810,3.048927073958915586,1.018789124646250812,1.018789538117682001),(2,.788633634976452832,.788634762384387862,18.651966288429766235,18.651992727503683453)]:
        assert loM<=rows[i][4]<=hiM and loD<=rows[i][5]<=hiD
    save('spin/summary.csv','N j E0 gap chi_M chi_D D_over_M fold_from_04 first_M first_D',rows)
def gas():
    rows=[]
    for dim,n,c,m,nd,nt,d,p,h,t,rat,nd2,nt2,time in np.loadtxt('gas/direct.txt'):
        for rs in [1,2]:
            rows.append([int(dim),int(n),c,rs,int(m),d,t*rs**2,rat*rs**2,(1-t/(p+h)),nd2*rs**2,nt2*rs**4])
    assert len(rows)==24
    panel=[]
    for name in ('direct','holdout'):
        series=np.loadtxt('gas/'+name+'.txt')
        assert len(series)==(12 if name=='direct' else 8)
        for a,b in zip(series[::2],series[1::2]):
            assert a[0]==2 and b[0]==3 and a[2]==b[2]
            assert np.allclose([a[9]/a[6],b[9]/b[6]], [a[10],b[10]],rtol=1e-12,atol=0)
            x,y=a[10]/a[11],b[10]/b[11]
            panel.append([name,a[2],int(a[1]),int(b[1]),a[10],b[10],x,y,int(a[10]>b[10] and x<y)])
    save('gas/pairs.csv','panel cutoff N2 N3 R2 R3 adjusted2 adjusted3 joint',panel)
    assert sum(r[-1] for r in panel if r[0]=='holdout')==3
    save('gas/summary.csv','dim N cutoff rs M doubles_E triples_channel_E ratio cancellation doubles_norm2 triples_norm2',rows)
def hub():
    rows=[]
    for b in 'OP':
        for n in range(4,15,2):
            lines=Path('hubbard/%s%d.log'%(b,n)).read_text().splitlines()
            if n==14 and b=="O":lines=[l for l in lines if l.startswith("open") or " E " in l]
            assert len(lines)==6
            for row in lines[1:]:
                if 'skipped' in row:continue
                u,*fields=row.split()
                vals=list(map(float,fields[1::2]))
                assert len(vals)==9 and max(vals[6:8])<1.e-7
                rows.append([b,n,int(u),*vals])
    save('hubbard/summary.csv','boundary N U E K p0 density cross local residual check_error cpu',rows)
if __name__=='__main__':
    spin();gas();hub()
