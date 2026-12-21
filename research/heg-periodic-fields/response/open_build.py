"""Occupy either member of the tied pair independently in each spin block."""
from pathlib import Path
d={}
exec(Path('response/build.py').read_text().split('exec(code,')[0],d)
exec(d['code'].split("make('sites'")[0],d)
exec(Path('lattice/backflow_build.py').read_text().split('subprocess.run(')[0],d)
src=d['inject'](d['src']).replace('g,lap,true);','g,lap,full);')
assert src.count('auto w=site+(j/2)*D;')==1 and src.count('auto v=site+l;')==1
src=src.replace('auto w=site+(j/2)*D;','auto w=site+(spin&&j==30?49:j);').replace('auto v=site+l;','auto v=site+(spin&&l==30?49:l);')
d['make']('frontier',src)
