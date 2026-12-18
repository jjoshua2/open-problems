from pathlib import Path
s=Path('nodes/state.py').read_text()
s=s.replace('    shells=np.unique(m)','    sort=np.argsort(m,kind="stable")\n    q,m=q[sort],m[sort]\n    shells=np.unique(m)')
s=s.replace('    def single(params,x):','''    sig=xp.asarray(np.where(np.arange(n)<u,1.,-1.))
    G=q[m<=4]
    G=np.vstack((G,-G))
    occq=np.vstack((np.zeros((1,d),dtype=int),q[m<=shells[occ-1]]))
    dots=G@occq.T
    g2=(G**2).sum(1)[:,None]
    high=g2+2*dots+(occq**2).sum(1)[None,:]>shells[occ-1]
    W=xp.asarray(np.exp(-.06*k*k*g2)/(.4+k*k*(.5*g2+dots)))
    Q=xp.asarray(high)
    perp=xp.asarray(high & (g2==1) & (dots==0))
    G=xp.asarray(k*G.T)
    def single(params,x):''')
s=s.replace('        # One pairing', '''        if c.shape[0]>17:
            co,si=xp.cos(k*pos),xp.sin(k*pos)
            def flow(a):
                return k*a*(si*(a*co).sum(0)-co*(a*si).sum(0))
            y+=c[17]*flow(sig[:,None])+c[18]*flow(1.)
        # One pairing''')
s=s.replace('        sign,mag=xp.linalg.slogdet(1+kernel(xp.cos(ph))+kernel(xp.sin(ph)))','''        if c.shape[0]>19:
            gp=pos@G
            gc,gs=xp.cos(gp),xp.sin(gp)
            def modes(a):
                C,S=(a*gc).sum(0),(a*gs).sum(0)
                return a*(gc*C+gs*S)-1.,a*(gs*C-gc*S)
            cr,ci=modes(1.)
            sr,si=modes(sig[:,None])
            wc=W*(c[19]+c[20]*Q)+c[22]*perp
            ws=W*(c[21]*Q)
            re=1.+cr@wc+sr@ws
            im=ci@wc+si@ws
            nocc=occq.shape[0]-1
            a,sn=xp.cos(ph),xp.sin(ph)
            orbc=xp.concatenate([a[:,:nocc]*re[:,1:]-sn[:,:nocc]*im[:,1:],a[:,nocc:]],1)
            rs=xp.concatenate([sn[:,:nocc]*re[:,1:]+a[:,:nocc]*im[:,1:],sn[:,nocc:]],1)
            matrix=re[:u,:1]*re[u:,0]+kernel(orbc)+kernel(rs)
        else:matrix=1+kernel(xp.cos(ph))+kernel(xp.sin(ph))
        sign,mag=xp.linalg.slogdet(matrix)''')
Path('modes/state.py').write_text(s)
