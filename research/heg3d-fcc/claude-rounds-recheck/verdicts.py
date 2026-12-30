"""verdicts.py : table of the two-start tests in this folder's runs, into the log between the markers"""
import json,glob,re
PR={136:465,184:508,178:545,140:551,188:557,226:563,232:569,274:575,130:581,244:624}; RS=[30,40,50,60,70,80]
plain={274:{30:-22622.37,40:-17605.58,50:-14435.65,60:-12247.3,70:-10644.3,80:-9418.02},136:{30:-22613.35,40:-17604.40,50:-14437.21,60:-12250.40,70:-10647.84,80:-9421.85},226:{30:-22657.3+30.2,40:-17630.9+22.4,50:-14461.0+23.0,60:-12272.4+22.5,70:-10666.0+19.8,80:-9438.0+18.1},178:{30:-22649.1+39.3,40:-17630.4+30.4,50:-14461.4+27.8,60:-12271.6+24.2,70:-10666.6+21.2,80:-9437.5+18.1},130:{30:-22694.5+31.1,40:-17657.6+27.3,50:-14478.2+25.8,60:-12283.2+22.7,70:-10675.5+20.6,80:-9444.8+18.2},232:{30:-22611.6,40:-17602.0,50:-14434.8,60:-12247.9,70:-10645.2,80:-9418.9},184:{40:-17608.8}}
lst={274:[-22453.1,-17482.4,-14334.8,-12160.3,-10572.5,-9343.1],136:[-22439.0,-17477.6,-14335.6,-12169.3,-10578.4,-9358.3],226:[-22553.1,-17554.8,-14340.3,-12205.6,-10578.3,-9386.2],178:[-22540.4,-17544.5,-14331.7,-12206.3,-10574.9,-9382.2],130:[-22599.9,-17576.6,-14357.1,-12218.9,-10588.8,-9392.5],232:[-22434.0,-17447.9,-14338.7,-12157.1,-10571.7,-9348.2],184:[0,-17481.8]}
P136={30:(-22654.98,.63),40:(-17636.47,.40),50:(-14466.07,.25),60:(-12275.57,.19),70:(-10670.11,.13),80:(-9442.14,.11)}
rows=[]
for f in glob.glob('runs/scr_*.json'):
    r=json.load(open(f)); _,n,_,u,d,rs=r['cell'].split('_'); n,rs=int(n),int(rs)
    if 'published' not in r:
        q=dict(energy=P136[rs][0],error=P136[rs][1]) if n==136 else json.load(open(glob.glob(f'/home/claude/rq/research/heg3d-fcc/claude-q15-rounds/logs/o{n}*_{rs}.json')[0])); r.update(published=q['energy'],published_se=q['error']); r['shift']=r['energy']-q['energy']; r['shift_se']=(r['error']**2+q['error']**2)**.5
    g=abs(r['high']-r['low'])/(r['high_se']**2+r['low_se']**2)**.5; z=r['shift']/r['shift_se']; v='**unresolved**' if r['warm']>=240 or g>3 else ('sound' if abs(z)<=3 else '**fails**')
    rows.append((n,rs,f"| {n} ({u}:{d}) | {rs} | #{PR[n]+RS.index(rs)} | {r['published']:.2f} ± {r['published_se']:.2f} | {r['energy']:.2f} ± {r['error']:.2f} | {r['shift']:+.1f} ± {r['shift_se']:.1f} | {('%.0f'%r['D_published']) if 'D_published' in r else {(184,40):'4',(226,40):'36'}.get((n,rs),'not saved')} | {r['D_high']:.0f}, {r['D_low']:.0f} ± {r['D_se']:.0f} | {r['warm']} | {lst[n][RS.index(rs)]-r['energy']:.0f} | {plain[n][rs]-r['energy']:+.0f} | {v} |"))
t="| electrons | rs | entry | published | settled, fresh | shift | D, end of published run | D settled, two starts | warm-up blocks | below the listed value | below our plain state | verdict |\n|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|\n"+'\n'.join(x[2] for x in sorted(rows)); print(t)
L='/home/claude/index/log/2026-12-30-X-rounds-fcc-strict-recheck-CLAUDE.md'; s=open(L).read(); a,b='<!-- verdicts start -->','<!-- verdicts end -->'
if a not in s: s=s.replace('\n**Decision.**',f'\n**Two-start test of the other cells** (`screen.py`, 2,048 samples or 1,024 where D matches; the rows of 188, 184, 140 and 244 electrons are with the fcc 169 session, which logs them itself).\n\n{a}\n{b}\n\n**Decision.**')
s=s[:s.index(a)+len(a)]+'\n'+t+'\n'+s[s.index(b):]; open(L,'w').write(s)
