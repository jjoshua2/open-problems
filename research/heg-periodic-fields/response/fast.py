"""Re-evaluate wavefunctions on saved coordinates with the cached potential."""
from pathlib import Path
head={}
exec(Path('response/build.py').read_text().split('exec(code,')[0],head)
code=head['code']
a=code.index('def inject(');b=code.index("d={};exec(Path('origins")
code=code[:a]+code[b:]
code=code.replace('response/{name}.so','response/probe{name}.so').replace("    cmd=",'''    s=s.replace('V+potential(x)','0.').replace('w<((out||spec)?(int)waves.size():low)','w<low')
    cmd=''')
exec(code,head)
