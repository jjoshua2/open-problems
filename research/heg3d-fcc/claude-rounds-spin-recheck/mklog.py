# writes the log on research-index from runs/scr_*.json
import json,csv,os,re
I='/home/claude/index/'; ent={r['pr'] if 'pr' in r else list(r.values())[0]:r for r in csv.DictReader(open(I+'data/entries.csv'))}; K=list(next(iter(ent.values())).keys()); pr,inst,en,sg=K[0],K[2],K[3],K[4]
PR={**{f'fcc_140_P_105_35_{r}':551+i for i,r in enumerate((30,40,50,60,70,80))},**{f'fcc_184_P_115_69_{r}':n for r,n in ((30,508),(50,510),(60,511),(70,512),(80,513))},**{f'fcc_188_P_141_47_{r}':557+i for i,r in enumerate((30,40,50,60,70,80))},**{f'fcc_244_P_183_61_{r}':624+i for i,r in enumerate((30,40,50,60,70,80))}}
listed={r['instance_id'].split('/')[1]:float(r['listed_energy'])*1e6 for r in csv.DictReader(open(I+'data/progress.csv')) if r['instance_id'].startswith('HEG3D/fcc') and r['listed_energy']}
rows=[];cnt=dict(sound=0,fails=0,unresolved=0);todo=[];S=[]
for c,n in PR.items():
    f=f'runs/scr_{c}.json'
    e=ent[str(n)]; assert e[inst]=='HEG3D/'+c,(n,e[inst])
    if not os.path.exists(f): todo.append(f'#{n}'); continue
    r=json.load(open(f)); assert abs(float(e[en])*1e6-r['published'])<.02,(n,e[en],r['published'])
    st=abs(r['high']-r['low'])/(r['high_se']**2+r['low_se']**2)**.5; z=r['shift']/r['shift_se']; settled=r['warm']<240 or 'agree' in open(f'runs/scr_{c}.log').read()
    v='unresolved' if not settled or st>3 else 'fails' if abs(z)>3 else 'sound'; cnt[v]+=1; S.append((r['shift'],r['shift_se'],v)); L=listed[c]
    rows.append(f"| {c[4:]} | #{n} | {r['published']:.2f} ± {r['published_se']:.2f} | {r['energy']:.2f} ± {r['error']:.2f} | {r['shift']:+.2f} ± {r['shift_se']:.2f} ({z:+.1f}) | {st:.1f} | {r['D_high']:.0f}, {r['D_low']:.0f} ± {r['D_se']:.0f} | {r['D_published']:.0f} ± {r['D_published_se']:.0f} | {r['warm']} / {r['samples']:,} | {'**'+v+'**' if v!='sound' else v} | {'yes' if r['energy']+3*r['error']<L else 'NO'}, by {L-r['energy']:.0f} |")
ok=[(a,b) for a,b,v in S if v=='sound']; w=[1/b**2 for a,b in ok]; pool=(sum(a*q for (a,b),q in zip(ok,w))/sum(w),sum(w)**-.5) if ok else (0,0); chi=sum((a/b)**2 for a,b in ok)
if __name__=='__main__': print('\n'.join(rows)); print(cnt,'todo',todo,'pooled shift of sound rows %.2f +- %.2f, chi2 %.1f / %d'%(*pool,chi,len(ok)))
