# SPDX-License-Identifier: Apache-2.0
"""Generate the signed energy summary from four compact records. Standard library."""
import argparse
import json
from pathlib import Path
from html import escape

HERE=Path(__file__).parent
INK='#172e42'
MUTED='#4e6679'
OLD='#34689b'
NEW='#00766b'
CRYSTAL='#ad5035'
GRID='#d7e1e9'
GOLD='#854867'

def read(name):
    return json.loads((HERE/'data'/(name+'.json')).read_bytes())

def render():
    s,h,t,v=map(read,('study','shared','twistGap','fresh'))
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="806" viewBox="0 0 1120 806" role="img" aria-labelledby="title desc">',
         '<title id="title">Polarized electron gas at radius 33</title>',
         '<desc id="desc">The crystal is lower at 64. The mean gap at 128 is unresolved. Error bars are one chain standard error.</desc>',
         '<rect width="1120" height="806" fill="white"/>',
         '<g font-family="DejaVu Sans, Arial, sans-serif">']
    def text(x,y,label,size=15,color=INK,weight=400,anchor="start"):
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}" font-weight="{weight}">{escape(str(label))}</text>')
    def line(a,b,c,d,col=GRID,w=1):
        svg.append(f'<path d="M{a:.2f} {b:.2f}L{c:.2f} {d:.2f}" stroke="{col}" stroke-width="{w}"/>')
    def panel(x,y,title,sub,rows,ticks,step=35,dec=3):
        text(x,y,title,19,INK,700)
        text(x,y+23,sub,14,MUTED)
        width=239
        start=x+139
        def pos(val):
            return start+width*(val-ticks[0])/(ticks[-1]-ticks[0])
        end=y+42+len(rows)*step
        for val in ticks:
            color=MUTED if val==0 else GRID
            line(pos(val),y+42,pos(val),end,color,1.6 if val==0 else 1)
            text(pos(val),end+18,f'{val:g}'.replace('-','−'),12,MUTED,anchor='middle')
        for j,(label,(val,se),color) in enumerate(rows):
            cy=y+42+(j+.5)*step
            text(x,cy+5,label,14,color,600)
            a,b=pos(val-se),pos(val+se)
            assert a>=start-1 and b<=start+width+1,(label,val,se)
            line(a,cy,b,cy,color,2)
            for r in (a,b):
                line(r,cy-4,r,cy+4,color,1.6)
            svg.append(f'<circle cx="{pos(val):.2f}" cy="{cy}" r="5" fill="{color}" stroke="white" stroke-width="1"/>')
            text(x+516,cy+5,f'{val:+.{dec}f} ± {se:.{dec}f}'.replace('-','−'),13.5,INK,anchor='end')
    text(34,40,'Polarized 2D electron gas  ·  rₛ = 33',26,INK,700)
    text(34,69,'Triangular cells    /    µHa per electron    /    Points show estimates and bars show one chain standard error.',16,MUTED)
    line(34,89,1087,89)
    gap=[]
    for n in ('64','128'):
        for z in ('10','11','all'):
            label='Mean' if z=='all' else 'Twist '+z
            a=s[n]['local']['panels'][z]['gap']['E']['value']
            gap.append((n+'   '+label,a,INK if z=='all' else OLD))
    panel(34,123,'Fluid minus crystal','Positive favors the crystal. Means give each twist half weight.',gap,[-.5,0,.5,1,1.5,2,2.5])
    a=t['128']
    panel(574,123,'Twist 11 minus twist 10 at 128','The two gap rows reuse the same direct fluid observations.',[
        ('Fluid',a['fluid'],OLD),('Crystal',a['crystal'],CRYSTAL),
        ('Gap, direct',a['rawGap'],INK),('Gap, paired C',a['pairedGap'],INK),
        ('Shared fluid',v['contrast']['E']['value'],NEW)],[-1,0,1,2,3],42)
    line(34,420,1087,420)
    for x,p,heading,color in [(34,'G','Fluid',OLD),(574,'C','Crystal',CRYSTAL)]:
        rows=[]
        for n in ('64','128'):
            for b,name in [('carry','Carry 2'),('local','Local 0')]:
                rows.append((n+'   '+name,h[n][b]['all'][p]['sharing']['value'],color))
        if p=='G':
            rows.append(('128   Fresh',v['mean']['gainPrice']['value'],NEW))
        else:
            rows.append(('128   Short',read('directC')['mean']['gainPrice']['value'],NEW))
        panel(x,459,heading+' energy saved by sharing','Positive favors the shared coefficients over the local fit.',rows,[-.02,0,.02,.04,.06],35,4)
    line(34,707,1087,707)
    text(34,736,'The green rows use new chains. The short crystal run has ¼ the fluid sample count and a split warning at twist 11.',15,INK)
    text(34,762,'Paired C uses a two-sided crystal bridge. Lower panels use the gradient identity within each phase.',15,INK)
    text(34,788,'Uncertainty in the paired savings does not describe the absolute energies or a thermodynamic extrapolation.',14,MUTED)
    svg.append('</g></svg>')
    return '\n'.join(svg)+'\n'

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--save',action='store_true')
    out=HERE/'comparison.svg'
    if ap.parse_args().save:
        image=render()
        with out.open('x') as f:
            f.write(image)
    else:
        assert render()==out.read_text()
