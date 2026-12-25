"""assemble run.py: python mkrun.py x16b.pkl st1.pkl OUTDIR"""
from final import *; import os
I,T,bx,sx,A0,err=pickle.load(open(sys.argv[1],'rb')); J,bl,sl,_=pickle.load(open(sys.argv[2],'rb')); out=sys.argv[3]; os.makedirs(out,exist_ok=True)
wrap=lambda s:'"""\n'+'\n'.join(s[k:k+4000] for k in range(0,len(s),4000))+'"""'
P=[open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'part%d.py'%k)).read() for k in (1,3,2,4)]; txt=''.join(P); SI,DO=eval(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'plan.txt')).read())
for a,b in (('@@TEMP@@',str(int(round(T*2**20)))),('@@BX@@','%r,%r'%(bx,sx)),('@@BL@@','%r,%r'%(bl,sl)),('@@DX@@',',\n'.join(wrap(enc(v)) for v in I)),('@@DL@@',',\n'.join(wrap(enc(v)) for v in J)),('@@PLAN@@','SINGLE=%s          # (step, momentum) of the rounds in single and in double precision\nDOUBLE=%s'%(SI,DO))): assert txt.count(a)==1,a; txt=txt.replace(a,b)
open(out+'/run.py','w').write(txt); print(os.path.getsize(out+'/run.py'),'bytes')
