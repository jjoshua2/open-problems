from pathlib import Path
s=Path('order/spatial.cpp').read_text()
s=s.replace('F=12+2*B','F=24+2*B')
s=s.replace('vector<vector<int>> adj(n);','vector<array<double,6>> factors(n*n); vector<vector<int>> adj(n);')
s=s.replace('rad[i*n+j]=r;', '''rad[i*n+j]=r;
    {double cx=cos(dx*2*M_PI/L),cy=cos(dy*2*M_PI/L),u=2*cx*cx-1,v=2*cy*cy-1;
    factors[i*n+j]={1.,(cx+cy)/2,cx*cy,(u+v)/2,(u*cy+v*cx)/2,u*v};}''')
s=s.replace('f[4]+=dis;', '''f[4]+=dis;
      for(int g=0;g<6;g++){
        f[F-12+2*g]+=raw*factors[id][g];
        f[F-11+2*g]+=dis*factors[id][g];
      }''')
Path('order/spectrum.cpp').write_text('#include <array>\n'+s)
