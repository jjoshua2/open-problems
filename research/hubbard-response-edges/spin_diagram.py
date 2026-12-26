"""Plot the two certified boundary tables. Requires only standard-library Python."""
from fractions import Fraction as F
from pathlib import Path
from first_uniform import bracket as first
from sat_uniform import bracket as second
from html import escape

def draw():
    g=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1100 670" role="img" aria-labelledby="heading detail">',
       '<title id="heading">The spin-2 region widens on a periodic 4 by 3 Hubbard torus</title>',
       '<desc id="detail">Six electrons. As diagonal hopping goes from minus .35 to minus .30, the first crossing rises from U 3.07 to 4.81 and saturation from 6.06 to 11.51. At U equals 6 the ground spin is always two.</desc>',
       '<rect width="1100" height="670" fill="#fff"/>',
       '<g font-family="DejaVu Sans,Arial,sans-serif" fill="#142D42">']
    def text(x,y,value,size=17,color='#142D42',anchor='start',weight=400):
        g.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" text-anchor="{anchor}" font-weight="{weight}">{escape(value)}</text>')
    def line(x,y,a,b,c,width=1,dash=''):
        more=f' stroke-dasharray="{dash}"' if dash else ''
        g.append(f'<line x1="{x}" y1="{y}" x2="{a}" y2="{b}" stroke="{c}" stroke-width="{width}"{more}/>')
    def path(points,fill,stroke='none',width=1):
        p=' '.join(f'{x:.3f},{y:.3f}' for x,y in points)
        tag='polyline' if fill=='none' else 'polygon'
        g.append(f'<{tag} points="{p}" fill="{fill}" stroke="{stroke}" stroke-width="{width}"/>')
    text(36,42,'The spin-2 interval widens as diagonal hopping increases',29,weight=700)
    text(37,75,'Periodic 4 × 3 Hubbard lattice   /   Six electrons   /   Nearest hopping = 1',18,'#486477')
    x=lambda t:96+858*t
    y=lambda v:550-36*v
    text(22,118,'U',20,weight=700)
    n=256
    curves=[[],[]]
    for i in range(n+1):
        p=(F(i,n)-7)/20
        a,b=first(p)
        c,d=second(p)
        assert 0<a<b<6<c<d<12
        for row,u in zip(curves,[(a+b)/2,(c+d)/2]):
            row.append((x(i/n),y(float(u))))
    bottom=[(x(0),y(0)),(x(1),y(0))]
    top=[(x(0),y(12)),(x(1),y(12))]
    for lo,hi,col in [(bottom,curves[0],'#E4EFFC'),(curves[0],curves[1],'#D5F0E8'),(curves[1],top,'#FBEAD4')]:
        path(lo+hi[::-1],col)
    for i in range(6):
        X=x(i/5)
        line(X,y(0),X,y(12),'#BDCFD4')
        text(X,580,f'−0.{35-i}',17,anchor='middle')
    for v in range(0,13,2):
        line(x(0),y(v),x(1),y(v),'#B9C9D0' if v!=6 else '#35665E',1 if v!=6 else 1.7,'' if v!=6 else '7 6')
        text(75,y(v)+6,str(v),17,anchor='end')
    line(x(0),y(0),x(1),y(0),'#466174',1.5)
    line(x(0),y(0),x(0),y(12),'#466174',1.5)
    for row,c,label in zip(curves,['#285789','#935623'],['4.806','11.515']):
        path(row,'none',c,3.5)
        text(970,row[-1][1]+6,label,18,c,weight=700)
    for X,Y,c,s in [(352,y(9.05),'#774416','Spin 3'),(525,y(6.93),'#155C51','Spin 2'),(525,y(1.03),'#214F79','Spin 0')]:
        text(X,Y,s,27,c,'middle',700)
    text(525,614,'Diagonal hopping p',19,anchor='middle',weight=700)
    text(36,652,'Each boundary has two tied ground multiplets. The dashed line at U = 6 stays in spin 2.',17,'#486477')
    g+=['</g>','</svg>']
    Path('spin_diagram.svg').write_text('\n'.join(g)+'\n')
if __name__=='__main__':draw()
