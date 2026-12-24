from old_car import run,Q
for N,scale,targets in [(16,Q(91792509,100000000),{'30':'3/25'}),(91,Q(44581993,50000000),{'30':'13/100','40':'21/200'}),(169,Q(2243221,2500000),{'30':'13/100'})]:
    run(N,Q(1),scale,Q(11,10),Q(27,10),N,0,tight=True,selected={f'HEG2D/triangular_{N}_P_{N}_0_{rs}':b for rs,b in targets.items()})
