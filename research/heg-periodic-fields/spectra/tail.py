"""Angular response where finite noninteracting momentum sets have zero twist contrast."""
from law import *
def run():
    out={}
    for seed in (145100000,146100000):
        s,A=get(32,seed)
        v=weights()
        assert np.all(s[:,q>=3]==1)
        rec={}
        for label,i,j in [('11-01',1,2),('11-10',1,0),('01-10',2,0)]:
            delta=A[i]-A[j];obs=delta@v;tail=delta@(v*(q>=3))
            # Use the same 16-chain groups as the per-twist spectral analysis.
            byBand=delta@(mask*v).T
            rec[label]=dict(tail=summary(tail),all=summary(obs),band=summary(byBand),byStart=[summary(tail[a::2]) for a in [0,1]])
        out[str(seed)]=rec
        print(seed,rec['11-01']['tail'],rec['11-01']['all'],flush=True)
    save('highQ',out)
if __name__=='__main__':run()
