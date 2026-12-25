import lattices as L, softmode as S
def show(n,r):
    T,G=r['T'],r['S']
    print(f"{n:22s} N{r['N']:3d} e={r['e']:.6f} res={r['res']:.0e} S2={r['S2']:.0e} | gap1={r['gap1']:.4f} T: om={T['omega']:.4f} sg={T['sigma']:.4f} gap={T['gap']:.4f} Z={T['Z']:.3f} vol={T['vol']:.2f}"+(f" | S: om={G['omega']:.4f} sg={G['sigma']:.4f} gap={G['gap']:.4f} Z={G['Z']:.3f}" if G else '')+f" t={r['time']:.0f}s",flush=True)
if __name__=='__main__':
    for n,c in [('dimers',L.ladder(6,50.)),('chain16',L.chain(16)),('MG16',L.chain(16,.5)),('sq4x4 .5',L.square([(4,0),(0,4)],.5)),('sq20',L.square([(4,2),(-2,4)])),('sq20 .5',L.square([(4,2),(-2,4)],.5)),('kag12',L.kagome([(2,0),(0,2)])),('kag18',L.kagome([(1,2),(3,0)])),
      ('ss16 .5',L.shastry([(2,0),(0,2)],.5)),('cb16',L.checkerboard([(2,2),(2,-2)])),('pyr16',L.pyrochlore([(-1,1,1),(1,-1,1),(1,1,-1)])),('star18',L.star([(1,1),(-1,2)])),('shu12',L.shuriken([(1,1),(-1,1)])),('shu18',L.shuriken([(1,1),(-1,2)])),('ml18',L.mapleleaf([(1,1),(-1,2)])),('tri12',L.triangular([(2,2),(-2,4)]))]:
        show(n,S.analyse(*c[:2]))
