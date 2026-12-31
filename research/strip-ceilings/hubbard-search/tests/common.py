import sys,types,time
sys.path.insert(0,'/home/user/hub')
def load(path='/home/user/hub/run/t1.py',name='m'):
    m=types.ModuleType(name); m.__file__='x'; exec(compile(open(path).read(),'run.py','exec'),m.__dict__); return m
