from fit_terms import *
C2,C3=As,S
C4=C-C2-C3
def detail_models(rows,penalty=.01):
    def model(axes):return fit(rows,ref,axes,penalty)
    three=[P,Q,A,C2,C3,*R]
    return dict(three=model(three),four=model(three+[C4]),coupled=model([P,Q,C]),square=model([P,Q]),
                radial=model([P,Q,A,*R]),simple3=model([P,Q,A,C2,C3]),simple4=model([P,Q,A,C2,C3,C4]))
if __name__=='__main__':
    data={p.stem:unpack(np.load(p)['z']) for p in sorted(Path('detail').glob('*.npz'))}
    for keys,tests,spin in folds:
        if not set(keys).issubset(data.keys()):continue
        a=detail_models([data[k] for k in keys])
        print(keys,'C4',round(a['four'][6],2),round(a['simple4'][6],2))
        for k in tests:
            row=data[k]
            st={l:stats(row,v) for l,v in a.items()}
            print(k,*['%s %+.2f±%.2f/%.2f'%(l,*contrast(v,stats(row,ref))[:3]) for l,v in st.items()])
            print(*['%s-%s %+.2f±%.2f'%(i,j,*contrast(st[i],st[j])[:2]) for i,j in [('four','three'),('simple4','simple3'),('coupled','square'),('three','radial')]])
