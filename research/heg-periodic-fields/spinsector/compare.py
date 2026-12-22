"""Two-twist mean. Use paired parent differences for spin. Other parents are independent."""
from stripe import *
def combine(rows,weights=(.5,.5)):
    a,b=np.array(rows).T
    return [a@weights,np.linalg.norm(b*weights)]
def diff(a,b):return combine([a,b],[1.,-1.])
def collect(rs):
    tags=['trendLPM','trendLFM','moveLWCfm','moveLstripe','moveRstripe','windowLFM']
    def z(k,j):return load(k+str(j))['rows'][str(rs)]
    left={k:[z(k,j)['E'] for j in (0,1)] for k in tags}
    left['windowLFM'].reverse()
    # Pool by number of independent chains. Report the two unpooled runs as well.
    left['stripe']=[combine(x,[12/26,14/26]) for x in zip(left['moveLstripe'],left['moveRstripe'])]
    a={k:combine(v) for k,v in left.items()}
    results=dict(twists=left,mean=a,prior=diff(a['trendLPM'],a['trendLFM']),
      spinCost=combine([z('windowLFM',j)['cost'] for j in (0,1)]),singletGain=diff(a['trendLPM'],a['windowLFM']),
      stripeWin=diff(a['trendLFM'],a['stripe']),stripeCost=diff(a['stripe'],a['moveLWCfm']),
      stripeFirst=diff(a['trendLFM'],a['moveLstripe']),stripeRepeat=diff(a['trendLFM'],a['moveRstripe']))
    print(rs,{k:np.round(v,4) for k,v in results.items() if k not in ['twists','mean']})
    return results
if __name__=='__main__':save('comparison',{r:collect(r) for r in range(30,34)})
