import sys,os,pickle,numpy as np,torch
src=open(os.path.expanduser('~/lts/run.py')).read(); W=int(sys.argv[1]); mod,th=pickle.load(open(sys.argv[2],'rb')); assert mod.W==W; PLAN=sys.argv[3]; out=sys.argv[4]
os.environ['X']=sys.argv[5]
low=src[:src.index('# ============================================ UPPER END')]
iu=np.triu_indices(16,1); G=[]
for t in th: K=np.zeros((16,16)); K[iu]=t.double().numpy(); G.append(torch.linalg.matrix_exp(torch.tensor(K-K.T)).numpy())
r=lambda a: np.array2string(np.round(np.asarray(a,float),7)+0.,separator=',',threshold=10**9,max_line_width=118).replace(' ','')
f=['def edge_model(W):','    """Strip Hamiltonian whose ground state is used as the trial state (guessed, no accuracy needed)."""','    m=Model(W); A=np.array']
for nm,L,ys in(('h',mod.h,(0,1,W-2,W-1)),('v',mod.v,(1,2,W-2,W-1)),('d',mod.d,(0,1,W-3,W-2)),('f',mod.f,(0,1,2,W-3,W-2,W-1))):
    for y in ys: f.append(f'    m.{nm}[{y}]=A({r(L[y])})')
for q,a,b,T in mod.tri: f.append(f'    m.tri.append([{q},{a},{b},A({r(T)})])')
f.append('    return m'); f.append('GATES=np.array(['+',\n'.join(r(g) for g in G)+'])')
up=open('strip.py').read().split('\n',1)[1].split('if __name__')[0]
up=up.replace("def optimise(mod,plan,log=print,S=None,**k)","def optimise(mod,plan,log=print,S=None,limit=1e9,**k)").replace("for _ in range(n): S.sweep(**k)","for _ in range(n):\n            if time.time()-t<limit: S.sweep(**k)").replace(",round(time.time()-t,1),flush=True)",")")
uc=open('ucert.py').read(); uc=uc[uc.index('U=2.0'):]; us=open('useam.py').read().split('\n',1)[1]
main=f'''
def main():
    G=symmetries(SITES); terms=[(w,op) for w,*rep in WEIGHTS for op in orbit([tuple(p) for p in rep],G)]
    assert covers(SITES,terms,D,{{(1,0):1}}), 'weights do not average to the Hamiltonian'
    assert certify(SITES,terms,D,LOWER,say)
    say('lower end proved:',LOWER)
    S=optimise(edge_model({W}),[{PLAN}],say,limit=280)
    # the float32 numbers in S only define the state from here on
    A,C=S.AL,S.C[-1]; del S; gc.collect()      # free the search's working memory
    e=certified_upper(A,C,GATES,[rot(1),rot(-1),rot(-1)],say)
    hi=Fraction(math.ceil(Fraction(e)*10**7),10**7); say('upper end proved:',float(hi))
    print(json.dumps({{"interval":[str(LOWER),str(hi)]}}))
main()
'''
s=low+'# ============================================ UPPER END ============================================\n# ---------- untrusted search for a good strip state ----------\n'+up+'\n'+'\n'.join(f)+'\n\n# ---------- trusted evaluation ----------\n'+uc+us+main
open(out,'w').write(s); print(len(s))
