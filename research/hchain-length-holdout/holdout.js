// node holdout.js > residuals.csv. Fits use only short-chain energies.
'use strict'
const fs = require('node:fs')
const rows = fs.readFileSync(__dirname+'/inputs.csv','utf8').trim().split(/\r?\n/)
if (rows.shift()!=='N,R,e10,e22,e30,e50,large,compact,sampled,sigma,afqmc,pr')
  throw Error('unexpected input columns')

// Lagrange interpolation in inverse length, evaluated beyond the fit range.
// Inputs are energy per atom, never total energy.
function predict(n, train) {
  if (train.some(([k])=>k>=n) || new Set(train.map(x=>x[0])).size!==train.length)
    throw Error('holdout leakage or duplicate length')
  return train.reduce((s,[k,y])=>s+y*train.reduce((w,[j])=>
    j===k ? w : w*(1/n-1/j)/(1/k-1/j),1),0)
}
const result = []
const trainByR = new Map(), seen = new Set()
console.log('N,R,pr,pred_Ha,linear_error,old_error,new_error,compression,sample_delta,sample_z,afqmc_minus_pred,mean_error,loo_weight22,loo_error')
for (const row of rows) {
  const data=row.split(',').map(x=>x.trim()===''?NaN:Number(x))
  const [n,r,e10,e22,e30,e50,large,compact,sampled,sigma,afqmc,pr]=data
  if (data.length!==12 || !data.every(Number.isFinite) || !(sigma>0) ||
      ![70,102].includes(n) || ![1,1.4,1.8,2.8].includes(r) || seen.has(n+':'+r))
    throw Error('bad row '+row)
  seen.add(n+':'+r)
  const common=[[30,e30],[50,e50]]
  const anchors=[e10,e22,e30,e50].join(',')
  if (trainByR.has(r) && trainByR.get(r)!==anchors) throw Error('training mismatch')
  trainByR.set(r,anchors)
  const linear=predict(n,common)
  const old=predict(n,[[10,e10],...common])
  const next=predict(n,[[22,e22],...common])
  const micro=x=>(x*1e6).toFixed(6)
  const errors=[large-linear,large-old,large-next,compact-large,sampled-compact]
  result.push({r,old,next,large,fields:[n,r,pr,next.toFixed(12),...errors.map(micro),
    ((sampled-compact)/sigma).toFixed(6),micro(afqmc-next)]})
}
if (seen.size!==8) throw Error('incomplete grid')

// Diagnostic only. Hold both long lengths at a spacing out together.
for (const x of result) {
  let num=0, den=0
  for (const y of result) if (x.r!==y.r) {
    num+=(y.large-y.old)*(y.next-y.old)
    den+=(y.next-y.old)**2
  }
  if (!(den>0)) throw Error('degenerate calibration')
  const w=num/den
  const error=a=>((x.large-x.old-a*(x.next-x.old))*1e6).toFixed(6)
  console.log([...x.fields,error(.5),w.toFixed(6),error(w)].join(','))
}
