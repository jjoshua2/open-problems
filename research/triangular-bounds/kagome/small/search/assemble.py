"""python assemble.py X.pkl START.pkl OUT.py: ../run.py with other stored numbers (X.pkl from whole.py, START.pkl from start.py)"""
import sys,os,re,pickle; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'..','..','..','search','joints')); from coder import text
I,T,bx,sx,*_=pickle.load(open(sys.argv[1],'rb')); J,bl,sl,_=pickle.load(open(sys.argv[2],'rb')); s=open(os.path.join(HERE,'..','run.py')).read(); wrap=lambda v:'"""\n'+text(v)+'"""'
def put(pattern,new):
    global s
    assert len(re.findall(pattern,s))==1; s=re.sub(pattern,lambda m:new,s)
put(r'(?m)^TEMP=\d+',f'TEMP={round(T*2**20)}'); put(r'(?m)^BETA_X,STEP_X=[^;]*; BETA_L,STEP_L=.*$',f'BETA_X,STEP_X={bx!r},{sx!r}; BETA_L,STEP_L={bl!r},{sl!r}')
put(r'(?s)(?<=\nDATA_X=\[).*?"""(?=\])',',\n'.join(map(wrap,I))); put(r'(?s)(?<=\nDATA_L=\[).*?"""(?=\])',',\n'.join(map(wrap,J))); open(sys.argv[3],'w').write(s); print(len(s),'bytes')
