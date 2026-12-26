"""Render the two fixed auxiliary-weight comparisons in units of t per million sites."""
from pathlib import Path
from html import escape
import csv

def draw():
    rows=[]
    for n in (16,32):
        with open(f'newenv{n}_test.csv') as f:
            r,=[v for v in csv.DictReader(f) if v['rule']=='half' and float(v['aux'])==.5]
        rows.append(r)
    out=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1100 605" role="img" aria-labelledby="title info">',
         '<title id="title">Energy gained by changing the step near stripe cancellations</title>',
         '<desc id="info">The new step gains about 705 and 949 millionths per site relative to the two entry parents and 126 and 32 relative to the mixed steps on the same stripe sums. Only 6 by 16 clears the three-standard-error incremental gate.</desc>',
         '<rect width="1100" height="605" fill="white"/>','<g font-family="DejaVu Sans,Arial,sans-serif">']
    ink,gray,blue,green='#152E41','#486577','#215FA3','#067163'
    def text(x,y,s,size=17,c=ink,align='start',weight=400):
        out.append(f'<text x="{x}" y="{y}" fill="{c}" font-size="{size}" font-weight="{weight}" text-anchor="{align}">{escape(s)}</text>')
    def line(x,y,u,v,c,w=1):
        out.append(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{c}" stroke-width="{w}"/>')
    text(39,47,'Energy gained by changing the step near stripe cancellations',28,weight=700)
    text(40,82,'Fresh matched samples   /   40 chains per cell   /   Whiskers show one paired standard error',18,gray)
    def plot(y,title,k,maximum,step,labels):
        text(40,y,title,21,weight=700)
        X=lambda v:305+522*v/maximum
        for v in range(0,maximum+1,step):
            x=X(v)
            line(x,y+21,x,y+125,gray if v==0 else '#CDDAE2',1.4)
            text(x,y+148,str(v),15,gray,'middle')
        for i,(n,row,c) in enumerate(zip((16,32),rows,(blue,green))):
            g=-1e6*float(row[k]);e=1e6*float(row[k+'_se'])
            j=y+46+i*54
            text(42,j+6,'6×'+str(n),19,c,weight=700)
            text(125,j+6,labels[i],17)
            line(X(g-e),j,X(g+e),j,c,3)
            for v in [g-e,g+e]:line(X(v),j-9,X(v),j+9,c,2.5)
            out.append(f'<circle cx="{X(g)}" cy="{j}" r="7" fill="{c}"/>')
            text(880,j+6,f'{g:.1f} ± {e:.1f}',20,c,weight=700)
    plot(144,'Compared with each submitted parent','vs_pr',1200,200,['#225, eight','#287, single'])
    plot(360,'Compared with the mixed step on the same stripe sum','vs_mixed',200,40,['Eight positions','Three positions'])
    line(39,547,1060,547,'#CDDAE2')
    text(40,580,'Gains in millionths of t per site. Larger is better. Different scales. Research estimates only.',17,gray)
    out+=['</g>','</svg>']
    Path('envelope_gains.svg').write_text('\n'.join(out)+'\n')
if __name__=='__main__':draw()
