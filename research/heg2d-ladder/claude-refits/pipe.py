# python3 pipe.py CELL MAXROUNDS "blocks per round" FINALBLOCKS EPS NLEAP : sample, refit, repeat, then two fresh final runs. Resumable.
import sys,os,time,subprocess,re,glob,shutil,numpy as np
cell,R,bl,fb,eps,nl=sys.argv[1],int(sys.argv[2]),[int(x) for x in sys.argv[3].split(',')],int(sys.argv[4]),sys.argv[5],sys.argv[6]
KE=f'/mnt/project-files/heg2d-refits/{cell}'; WK=f'/home/claude/runs/{cell}'; os.makedirs(KE,exist_ok=True); os.makedirs(WK,exist_ok=True)
seedbase=sum(ord(a)*(i+3) for i,a in enumerate(cell))*100
def say(*a): print(time.strftime('%H:%M'),*a,flush=True); open(KE+'/pipe.log','a').write(' '.join(map(str,a))+'\n')
def run(cmd,log,env={}):
    with open(log,'a') as f: n=f.tell(); p=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,env={**os.environ,**env})
    o=open(log).read()[n:]
    if p.returncode: say('FAILED',cmd,o[-800:]); sys.exit(1)
    return o
cf=KE+'/start.npz' if os.path.exists(KE+'/start.npz') else 'pack'; r=1; done=None   # start.npz: coefficients borrowed from another cell
while r<=R:
    new=f'{KE}/c{r}.npz'; fl=f'{KE}/fit{r}.log'
    if not os.path.exists(new):
        W=f'{WK}/s{r}'; o=run(['python3','sample.py',W,cell,cf,str(seedbase+r),'64',str(20*bl[min(r,len(bl))-1]),eps,nl],f'{KE}/s{r}.log',{'BF':'0'})
        o=run(['python3','fit5.py',cell,f'{WK}/n{r}.npz',cf,'0.3',W],fl); shutil.copy(f'{WK}/n{r}.npz',new); say(cell,'round',r); say(o.strip())
        for f in glob.glob(W+'/b*.npz')[:-1]: os.remove(f)
    o=open(fl).read(); g=[(float(a),float(b)) for a,b in re.findall(r'held-out gain ([-+.\d]+) \+- ([.\d]+)',o)]; best=min(g,key=sum)
    es=float(re.search(r'sampled state \S+ \+- ([.\d]+)',o)[1])   # stop when the gain is unclear, or small against the error of a whole round
    if r>=(int(sys.argv[7]) if len(sys.argv)>7 else 3) and (best[0]>-1.5*best[1] or -best[0]<.5*es): say('round',r,'adds nothing clear, final is',cf); break
    cf=new; r+=1
if not os.path.exists(KE+'/final.npz'):
    if cf=='pack': say('no gain'); sys.exit()
    shutil.copy(cf,KE+'/final.npz')
for k in (1,2):
    W=f'{WK}/f{k}'; run(['python3','sample.py',W,cell,KE+'/final.npz',str(seedbase+50+k),'64',str(20*fb),eps,nl],f'{KE}/f{k}.log',{'ETA':'0','KEEP':f'{KE}/f{k}'})
say(run(['python3','finals.py',KE+'/f1',KE+'/f2'],KE+'/finals.log').strip())
