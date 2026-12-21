from screen import *
def repeat():
    g,v,c=start('26_30')
    seed=9326030
    x,t,fn=drawnew(g,v,c,seed,32,1536)
    h=x.shape[:2]
    e,kin,sg,l,G,_=details(g,x,c,v)
    np.savez(cache/'fresh26',x=x,e=e,G=G)
    z=dict(seed=seed,energy=descr(e.reshape(h)),logrh=rh(l.reshape(h)),gap=se((e-kin).reshape(h)),accept=t[1])
    print(z,flush=True)
    D=json.load(open(dest/'quad26_30.json'))['results']
    steps={k:np.array(D[k]['step']) for k in ('node','spin')}
    v3=np.array(json.load(open(dest/'quad14_30-2.json'))['results']['node']['step'][23:27])
    for key,co in [('from3',v3),('tie',[0.,-.015,0.,.00375])]:
        w=steps['node']*0
        w[23:27]=co
        steps[key]=w
    z['results']=score(g,x,e,G,v,c,steps)
    print([(k,a['gain']) for k,a in z['results'].items()],flush=True)
    (dest/'fresh26.json').write_text(json.dumps(z,indent=1))
if __name__=='__main__':repeat()
