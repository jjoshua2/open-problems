from pathlib import Path
s=Path('cycles/grok.py').read_text()
s=s.replace('        ph = y @ pairfreq','''        if "quad" in params:
            y=y+quad(xp,pos,L,u,params["quad"])
        ph = y @ pairfreq''')
assert s.count('y=y+quad')==1
s=s.replace('        return sign, base + t /','''        if "shell_mu" in params:
            base=base+correction(xp,pos,L,params["shell_mu"],params["shell_w"],True)
        return sign, base + t /''')
s+='\n'+Path('order/flow.py').read_text()+'\n'+Path('order/shell.py').read_text()
Path('order/state3.py').write_text(s)
