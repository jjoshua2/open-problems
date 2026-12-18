"""Build the six-shell and Gaussian pairing kernel of the two pinned AGP revisions."""
from pathlib import Path
s=Path('nodes/node.cpp').read_text().replace('NP=17','NP=21').replace('if(idx>=3)','if(idx>=6)')
s=s.replace('  double logv=0', '''  for(int i=0;i<m;i++)for(int j=0;j<m;j++){
   double t=0,h[D],b[D];
   for(int a=0;a<D;a++){
    double z=k*(y[i*D+a]-y[(m+j)*D+a]);
    t+=(1-cos(z))/(k*k);h[a]=sin(z)/k;b[a]=cos(z);
   }
   double w=c[20]*exp(-t);
   Mx[i][j]+=w;
   for(int a=0;a<D;a++){
    P[i][j][a]-=w*h[a];
    for(int d=0;d<D;d++)Q[i][j][a][d]+=w*(h[a]*h[d]-(a==d?b[a]:0));
   }
  }
  double logv=0''')
Path('nodes/agp.cpp').write_text(s)
