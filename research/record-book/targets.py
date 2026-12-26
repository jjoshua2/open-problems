"""One target table for every open problem we can say something about.
target = energy per particle (same units as progress.csv: S.S per site for spin models) that the exact ground state should reach or pass, and the rule behind it.
Rules, most trusted first: exact (solved by us) and converged tensor network; near-exact reference (record book, coupled cluster or neural states in gas3d); lattice vibrations
(3D crystals); exact dense limit; fixed-node value moved to Gamma, or 2D fixed-node energies and the size formula through them; curvature in a coupling (rigorous);
shares of the correlation energy that each method misses (Hubbard, J1-J2, 3D gas); size law."""
import sys,csv,pickle,re,collections
from groups import byid,INF
P={r['instance_id']:r for r in csv.DictReader(open('data/progress.csv'))}
f=lambda x: float(x) if x not in('',None) else None
SPIN=('J1J2','Heisenberg','ShastrySutherland')
fam=lambda i:i.split('/')[0]
OTHERS={}                           # energies of entries by other groups that QMBL has not measured yet, and of papers that it doesn't list yet
for r in csv.DictReader(open('others.csv')): OTHERS.setdefault(r['instance_id'],[]).append((float(r['energy']),'entry %s by %s'%(r['entry'],r['by']) if r['entry'] else r['by']))
best={}; k4={}
for i,r in P.items():
    l,o=f(r['listed_energy']),f(r['our_energy']); c=[(e,s) for e,s in((l,'listed'),(o,'ours'),*OTHERS.get(i,())) if e is not None]
    if c: best[i]=min(c)
    if i in byid: k4[i]=(0.25 if fam(i) in SPIN else 1)/byid[i][0]['N']
# listed energies that no state can have: 1% below the energy of the crystal, although the kinetic energy of the crystal is known (gas3d/crystal.py). The next best value counts
for i in ('HEG3D/sc_128_P_64_64_110','HEG3D/sc_128_P_64_64_200'): best[i]=(sorted(r['E'] for r in byid[i])[1]*k4[i],'listed')
# 20x20 Ising at h = 3: the variance of our state leaves at most 0.00004 per site, and the listed value lies 0.00006 lower (hub log 2026-12-24-Q-19-ising-21x21-Claude.md)
best['TFIsing/square_400_O_3']=(f(P['TFIsing/square_400_O_3']['our_energy']),'ours')
RANK={'exact':-1,'converged tensor network':-1,'near-exact reference':0,'lattice vibrations':1,'dense limit':1,'moved to Gamma':2,'fixed-node level':2,'curvature':3,'method shares':4,'size law':5}
T=collections.defaultdict(list)     # id -> (rank rule, target, sigma, note)
def add(i,rule,e,s,note):
    if i in best and e<=best[i][0]+1e-12: T[i].append((RANK[rule],rule,e,s,note))
REF={('extrapolated',m) for m in('FCIQMC','CCSDTQ','CCSDTQ5','DMRG','VMC','SBDMRG','MRCI+Q','MRCI-F12+Q','FCI','ph-AFQMC','Power-Lanczos')}|{('approximate','Transcorrelated FCIQMC'),('projected','ph-AFQMC')}
# what a published extrapolation is worth, as a share of the error of the paper's best state (extrap.py: 23 VMC and 8 DMRG values with an exact answer)
MISS={'VMC':.3,'Power-Lanczos':.3,'DMRG':.5,'SBDMRG':.5}
def spread(r,rows):
    """Error of a listed reference. The quoted error of an extrapolation is usually too small."""
    s=r['s'] or 0
    if r['bt']!='extrapolated' or r['method'] not in MISS: return s
    same=[q['E'] for q in rows if q['bt']=='variational' and q['ref']==r['ref'] and not q['flag'] and q['method'].split('-')[0]==r['method'].split('-')[0]]
    return max(s,MISS[r['method']]*(min(same)-r['E'])) if same else s
for i in best:
    if i not in byid: continue
    gas=fam(i).startswith('HEG'); rs=(byid[i][0]['params'] or {}).get('rs')
    c=[(r['E']*k4[i],spread(r,byid[i])*k4[i],r['method']+(' '+str(r['detail'])[:0])) for r in byid[i] if (r['bt'],r['method']) in REF and not (gas and r['method']=='ph-AFQMC' and rs and (rs>2 or fam(i)=='HEG2D')) and not(fam(i)=='Hchain' and r['method']=='ph-AFQMC' and r['bt']=='projected')]
    c=[x for x in c if x[0]<=best[i][0]+1e-12]      # a reference above the best state on record is too high
    if c:
        # the reference with the smallest error, exact-like methods first
        order=lambda x:(0 if any(q in x[2] for q in('FCIQMC','CCSDTQ','FCI','DMRG')) else 1, x[1] or 1)
        c.sort(key=order); add(i,'near-exact reference',c[0][0],c[0][1],c[0][2])
for r in pickle.load(open('data/room.pkl','rb')):
    small=(r['dim']==3 and r['N']<54 and r['rs']<=5) or (r['dim']==2 and r['rs']<1) or (r['dim']==3 and r['N']<27)
    if r['line'] is not None and r['ncell']>1 and not small and r['room']>0: add(r['id'],'size law',(r['E']-r['room'])*1e-6,0,'electron-gas size formula, best sibling cell')
import dense_2d,gas2d
for i,e,s,note in dense_2d.rows(): add(i,'dense limit',e,s,note)
for i,(e,s,note) in gas2d.targets().items(): add(i,'fixed-node level',e,s,note)
for r in csv.DictReader(open('data/fcc_gamma_targets.csv')):
    add(r['instance_id'],'moved to Gamma',float(r['exact_uHa_per_e'])*1e-6,float(r['exact_sigma'])*1e-6,'listed fixed-node value with the shell shift put back, less what its zeros cost')
import open_square as Q
m=Q.L>=10; cc,CC,_=Q.fit(Q.L[m],Q.e[m],Q.s[m],4)
for i in P:
    if i.startswith('Heisenberg/square_') and i.endswith('_O'):
        q,sq=Q.pred(cc,CC,byid[i][0]['N']**.5); add(i,'exact',q,sq,'size law through 14 exact simulation energies, open edges')
for w,E in {'0.01':0.0738350407763682,'0.015625':0.1034066993198593,'0.0277778':0.1606730834928845,'0.1':0.4407918880140720,'0.166667':2/3,'0.25':0.9301405798288994,'0.28':1.0216440136005173}.items():
    for i in P:
        if i.startswith('QDot2D/harmonic_2_O_1_1_w') and abs(float(i.split('_w')[1])-float(w))<1e-4: best[i]=(f(P[i]['listed_energy'])/2,'listed'); add(i,'exact',E/2,0,'two electrons, solved exactly by two methods')
for r in csv.DictReader(open('sse/results.csv')):
    i,E,sE=r['instance_id'],float(r['energy_per_site']),float(r['sigma'])
    if i.startswith('Heisenberg/square_'): continue          # the size law is sharper there; that run was its blind test
    # a variational energy is never below the exact one, so a listed value inside the error bar is taken as the answer
    add(i,'exact',best[i][0] if 0<E-best[i][0]<3*sE else E,sE,'our own simulation without a sign problem')
# tensor networks run to convergence: Ising squares up to 11x11 (hub log Q-19-ising, discarded weight 1e-9 to 2e-8) and the published impurity chains
ISING={'121_O_2':-2.4007601033,'121_O_2.5':-2.7424363534,'121_O_2.8':-2.991064,'121_O_2.9':-3.0807566,'121_O_3':-3.1721107,'121_O_3.1':-3.2645742447,'121_O_3.2':-3.3578535410,'121_O_3.5':-3.6411613406,'121_O_4':-4.1207113632,'100_O_3':-3.1699812,'64_O_3':-3.164199}
for k,E in ISING.items():
    i='TFIsing/square_'+k
    if i in P: best[i]=min(best.get(i,(9,'')),(E,'ours')); add(i,'converged tensor network',best[i][0],1e-6,'DMRG run until it stops moving')
for i in P:
    if i.startswith('Impurity/'): best.setdefault(i,(min(r['E'] for r in byid[i]),'listed')); add(i,'converged tensor network',best[i][0],2e-9*abs(best[i][0]),'published DMRG, last steps move it by 2 parts in a billion or less')
import hchain_targets as H
OPEN_ENDED=[]                       # target known, no variational value on record
for i in P:
    if not i.startswith('Hchain'): continue
    t=H.target(i)
    if not t: continue
    rule='near-exact reference' if t[2].startswith(('published','exact')) else 'size law'
    T.pop(i,None)
    if i in best: add(i,rule,min(t[0],best[i][0]) if t[0]-best[i][0]<3*t[1] else t[0],t[1],t[2])
    else: OPEN_ENDED.append((i,P[i]['stage'],t[0],t[1],rule,t[2]))
key=None
for l in open('data/size_rule.txt'):
    if l.startswith('('): key=l; continue
    m=re.search(r'e (\S+)  room >= (\S+) = (\S+)%  (\S+)\s+(\S+)$',l.rstrip())
    if not m or m[4]=='exact' or 'n=1.0' in key: continue
    N=int(re.search(r'N (\d+)',l)[1])
    if 'pyrochlore' in m[5]: continue          # boxes two cells wide (64, 96, 192 sites) lie lower than the cubic ones, so one size law can't hold them all
    if N>=96 and float(m[2])>1e-4: add(m[5],'size law',float(m[1])-float(m[2]),0,'neighbouring lattice sizes')
for l in open('data/audit2.txt'):
    m=re.search(r'E/N (\S+) \+- \S+ \((.*) (\S+/\S+)\) room >= (\S+) per',l)
    if m: add(m[3],'curvature',float(m[1])-float(m[4])*(1e-6 if m[3].startswith('HEG') else 1),0,'energy is concave in the coupling: smallest corrections that restore it (their weighted sum is proven, the split between cells is not)')
# the 3D gas: exact and nearly exact energies (gas3d/limits.py) and crystals (gas3d/crystal.py) take the place of everything else said about the same cell
for name,rule in (('exact',None),('crystals','lattice vibrations')):
    for r in csv.DictReader(open('gas3d/%s.csv'%name)):
        i,e,s=r['instance_id'],float(r['energy']),float(r.get('sigma') or 0); note=r.get('source') or r['note']
        if i not in best or note.startswith('rough'): T.pop(i,None); continue        # the joint fit takes those in and does better
        T.pop(i,None); add(i,rule or ('exact' if note.startswith(('full','simulation')) else 'near-exact reference'),min(e,best[i][0]) if e-best[i][0]<2*s else e,s,note)
for i in ('Heisenberg/pyrochlore-3x3x3_108_P','Heisenberg/pyrochlore-4x4x4_256_P'): add(i,'size law',-.4925,5e-4,'published extrapolated values at 128, 432 and 1024 sites, -0.4928 to -0.4921')
add('ShastrySutherland/square_256_P_J0.7_Jd1','size law',-0.383182,0,'6x6 exact and 12x12')
SHARE={r['instance_id']:r for r in csv.DictReader(open('method_shares.csv'))}
for i,r in SHARE.items():
    one=r['kinds_of_state']=='1'
    if i in P and not any(t[1] in ('exact','lattice vibrations') for t in T[i]): add(i,'method shares',float(r['target']),float(r['sigma']),'joint fit of what %s published states miss%s'%(r['methods'],', only one kind of state tried, so the room may be larger' if one else ''))
# corrections.csv: energies and targets that the rules above don't know, collected by hand with the work queues (queue/)
for r in csv.DictReader(open('corrections.csv')):
    i=r['instance_id']
    if r['best_energy'] and (i not in best or P.get(i,{}).get('stage')!='entered' or float(r['best_energy'])<best[i][0]): best[i]=(float(r['best_energy']),r['held_by'].split(' (')[0].split(',')[0])
    if r['target']: T[i]=[(-1,'corrected',float(r['target']),float(r['target_sigma'] or 0),r['note'])]+list(T.get(i,[]))
from heg_table import bulk
import method_shares
def ecorr(i):
    if fam(i) in method_shares.FAMILIES:
        c=method_shares.uncorrelated(i)
        if c is not None: return abs(c/method_shares.UNIT[fam(i)]-min(T[i])[2])
    if not fam(i).startswith('HEG'): return ''
    p=byid[i][0]['params']; a=i.split('_'); nu,nd,rs=int(a[-3]),int(a[-2]),float(a[-1]); return abs(bulk(3 if fam(i)=='HEG3D' else 2,rs,(nu-nd)/(nu+nd))[2])
out=[]
for i in T:
    b,src=best[i]; t=min(T[i]); 
    r=sorted((x for x in T[i] if (x[1]=='curvature' or (x[1],t[1])==('size law','method shares') and fam(i)!='HEG3D') and x[2]<t[2]),key=lambda x:x[2])
    if r: t=r[0]
    room=b-t[2]; out.append((i,P.get(i,{'stage':'untouched'})['stage'],b,src,t[2],t[3],room,100*room/abs(b),t[1],t[4],'; '.join('%s %.6g'%(x[1],x[2]) for x in sorted(T[i]) if x is not t)))
out.sort(key=lambda r:-r[7])
if __name__=='__main__':
    with open('data/targets.csv','w') as g:
        w=csv.writer(g); w.writerow('instance_id stage best_energy held_by target target_sigma room room_percent room_percent_of_correlation rule note other_rules'.split())
        for r in out: w.writerow([r[0],r[1],'%.9g'%r[2],r[3],'%.9g'%r[4],'%.1e'%r[5] if r[5] else '','%.2g'%r[6],'%.3f'%r[7],('%.2f'%(100*r[6]/ecorr(r[0])) if ecorr(r[0]) else ''),r[8],r[9],r[10]])
        for i,st,e,se,rule,note in OPEN_ENDED: w.writerow([i,st,'','none','%.9g'%e,'%.1e'%se,'','','',rule,note+'; no variational value on record',''])
    print(len(out),'cells with a target; in progress table',len(P),'; target but no value on record',len(OPEN_ENDED)); c=collections.Counter((fam(r[0]),r[8]) for r in out)
    for k,v in sorted(c.items()): print(k,v)
    for F in sorted({fam(r[0]) for r in out}):
        print(F)
        for r in [r for r in out if fam(r[0])==F][:int(sys.argv[1]) if len(sys.argv)>1 else 14]: print('    %-46s %-11s %-7s E %.6f target %.6f(%s) room %.2f%%  %s, %s'%(r[0],r[1],r[3],r[2],r[4],'%.0e'%r[5] if r[5] else '-',r[7],r[8],r[9]))
