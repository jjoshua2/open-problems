// Recheck the eight decompositions independently of the Lagrange predictor.
// node check.js (run after comparing holdout.js output with residuals.csv)
'use strict'
const read = name => require('node:fs').readFileSync(__dirname+'/'+name+'.csv','utf8')
  .trim().split(/\r?\n/).slice(1).map(row=>row.split(',').map(Number))
const input = read('inputs'), rows = read('residuals')
if (rows.length!==8 || input.length!==8) throw Error('grid')
function close(a,b,tolerance=1.1e-6) {
  if (!(Math.abs(a-b)<tolerance)) throw Error('mismatch '+a+' vs '+b)
}
for (const [k,raw] of input.entries()) {
  const [n,r,e10,e22,e30,e50,large,compact,sample,se,af,pr]=raw
  const [N,R,P,pred,linear,old,next,cost,delta,z,afError,mean,w,loo]=rows[k]
  if (N!==n || R!==r || P!==pr || !(se>0)) throw Error('row mismatch')
  // Newton divided differences, starting at 50 and 30.
  const slope=(e30-e50)/(1/30-1/50)
  const line=e50+(1/n-1/50)*slope
  function fit(m,value) {
    const second=((value-e30)/(1/m-1/30)-slope)/(1/m-1/50)
    return line+second*(1/n-1/50)*(1/n-1/30)
  }
  const p=fit(22,e22)
  close(p,pred,0.51e-12)
  close(linear,(large-line)*1e6)
  close(old,(large-fit(10,e10))*1e6)
  close(next,(large-p)*1e6)
  close(cost,(compact-large)*1e6)
  close(delta,(sample-compact)*1e6)
  close(z,(sample-compact)/se)
  close(afError,(af-p)*1e6)
  close(next+cost+delta,(sample-p)*1e6,2e-6)
  close(mean,(old+next)/2)
  const other=rows.filter(x=>x[1]!==r)
  // At an optimum the training residual is orthogonal to the predictor contrast.
  const gradient=other.reduce((s,x)=>s+(x[5]-x[6])*(x[5]*(1-w)+x[6]*w),0)
  close(gradient,0,0.00005)
  close(loo,(1-w)*old+w*next,0.00001)
}
console.log('rule,mae,rmse,max_abs')
for (const [id,name] of [[4,'linear'],[5,'old'],[6,'new'],[11,'mean'],[13,'leave_spacing_out']]) {
  const v=rows.map(x=>Math.abs(x[id]))
  const mae=v.reduce((s,x)=>s+x,0)/8
  const rms=Math.sqrt(v.reduce((s,x)=>s+x*x,0)/8)
  console.log([name,...[mae,rms,Math.max(...v)].map(x=>x.toFixed(3))].join(','))
}
