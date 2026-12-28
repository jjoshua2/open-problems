// Inputs priorBase, priorRitz, priorReceipt, latestExact.out[1], materialized from pinned manifest SHAs.
// Evaluate the pinned build.js, then next.js and pinned group.js; all chart weights unmodified.
function replay(base,ritz,receipt,exact,build,next,group,certify){
  const st=build(base,ritz[2].q,receipt.weights);
  const d=next(st,exact), aggregate=(A,B,same,batch)=>{
    let sums=new Map(),pairs=0,batchPairs=[];
    for(let i=0;i<A.length;i+=batch){
      let r=group(A,B,same,4,i,Math.min(A.length,i+batch));
      pairs+=r.pairs;batchPairs.push(r.pairs);
      for(let [k,c]of r.groups){let q=(sums.get(k)||0n)+BigInt(c);if(q)sums.set(k,q);else sums.delete(k)}
    }
    return {pairs,groups:[...sums].sort((a,b)=>a[0]-b[0]).map(([k,c])=>[k,String(c)]),batchPairs};
  };
  const x=aggregate(d.r,d.r,true,32), y=aggregate(d.r,d.rr,false,16);
  if(x.pairs+y.pairs>3000000)throw Error("prelock budget");
  return {counts:d.counts,rows:[x,y],certificate:certify([x,y],exact)};
}
