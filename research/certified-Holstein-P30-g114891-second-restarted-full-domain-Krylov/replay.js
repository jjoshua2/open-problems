function replaySecond(v,prior,third,fastGroup,certifySecond){
 const rr=v.rr,rrr=third(rr).rrr,aggregate=(A,B,same)=>{
  let sums=new Map(),pairs=0,batchPairs=[];
  for(let i=0;i<A.length;i+=24){let r=fastGroup(A,B,same,5,i,Math.min(A.length,i+24));pairs+=r.pairs;batchPairs.push(r.pairs);for(let [k,c]of r.groups){let z=(sums.get(k)||0n)+BigInt(c);if(z)sums.set(k,z);else sums.delete(k);}}
  return {pairs,groups:[...sums].sort((a,b)=>a[0]-b[0]).map(([d,c])=>[d,String(c)]),batchPairs};
 };
 if(rr.length*(rr.length+1)/2+rr.length*rrr.length>5000000)throw Error("prelocked pair budget");
 const a=aggregate(rr,rr,true),b=aggregate(rr,rrr,false);
 return {rows:[a,b],certificate:certifySecond([a,b],prior)};
}