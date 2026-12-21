"""Add a separately gated residual block to each prior evaluator."""
from pathlib import Path
import subprocess
root=Path('response')
s=Path('exchange/dipole.h').read_text()
z=s.replace('double dipole(', 'double extra_block(').replace('v=p[20]','v=p[30]').replace('double scale=p[21]', 'v+=quadrupole<D>(n,edges.data(),count,p+20,G,trace,full);\n double scale=2.').replace('if(p[22]>=1)','').replace('if(p[22]>=2)','')
head=s+Path('response/quad.h').read_text()+z+"""
template<int D> double correction(int n,double L,bool tri,const double*x,const double*p,double*g,double&lap,bool full){
 double c=dipole<D>(n,L,tri,x,p,g,lap,full);
 return c+extra_block<D>(n,L,tri,x,p+23,g,lap,full);
}
"""
code=Path('exchange/native.py').read_text().replace('exchange/{name}','response/{name}').replace('dipole<D>', 'correction<D>')
code=code.replace('    cmd=', '''    s=s.replace('#include "exchange/dipole.h"',head)
    cmd=''')
exec(code,dict(head=head))
