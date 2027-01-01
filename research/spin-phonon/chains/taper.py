"""Construct the weighted open-chain proposal from the uniform generator."""
from pathlib import Path
src=Path('generate.cpp').read_text()
def change(a,b):
    global src
    assert src.count(a)==1
    src=src.replace(a,b)
change('vector<int> id,reps,adj,offset;', 'vector<int> id,reps,adj,offset,weight,diagonal;')
change('for(int x:reps){','assert(n==20 && !period && k==10);\n        for(int x:reps){\n            int diag=0;')
change('adj.push_back(dest);','adj.push_back(dest); int w=min(j+1,19-j); weight.push_back(w); diag+=w;')
change('offset.push_back(adj.size());','diagonal.push_back(diag); offset.push_back(adj.size());')
change('s=(offset[i+1]-offset[i])*v[i];','s=diagonal[i]*v[i];')
change('s+=v[adj[j]];', 's+=weight[j]*v[adj[j]];')
change('scale*(edges*v[i]-2*s)','scale*(100*v[i]-2*s)')
change('Z(1)<<80','Z(1)<<36')
change('old-95','old-450')
change('step==190','step==250')
change('step<190','step<250')
change('string name="w/"','string name="w/taper"')
Path('weighted.cpp').write_text(src)
