"""Independent longer-burn checks on both flagged 128 stripe banks."""
from stripe import *
env=globals().copy()
s=inspect.getsource(run).replace("fn=adapt(lc,'run',[", """fn=adapt(lc,'run',[("tag='L'+name","tag='R'+name"),""")
s=s.replace("241000000+1000*j)","253000000+1000*j,448,3600,14)").replace("analyze('Lstripe'","analyze('Rstripe'")
a=inspect.getsource(analyze).replace("Lstripe0':500,'Lstripe1':600","Rstripe0':700,'Rstripe1':800")
exec(s+'\n'+a,env)
if __name__=='__main__':
    for j in (0,1):env['run'](j)
