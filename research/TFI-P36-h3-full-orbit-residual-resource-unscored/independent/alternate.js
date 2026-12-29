function audit(chart, result) {
 const ck=(a,m)=>{if(!a)throw Error(m)};
 const mod=x=>(x+12)%6, idx=(x,y)=>mod(x)+6*mod(y);
 const bit=Array.from({length:36},(_,i)=>2**i), edges=[];
 for(let y=0;y<6;y++)for(let x=0;x<6;x++)for(let [dx,dy] of [[1,0],[0,1]])edges.push([idx(x,y),idx(x+dx,y+dy)]);
 const key=(a,b)=>Math.min(a,b)*36+Math.max(a,b), es=new Set(edges.map(e=>key(...e)));
 const group=[], seen=new Set();
 for(let swap of [false,true])for(let dx of [1,-1])for(let dy of [1,-1])for(let a=0;a<6;a++)for(let b=0;b<6;b++){
  let p=bit.map((_,i)=>{let x=i%6,y=i/6|0;return swap?idx(dx*y+a,dy*x+b):idx(dx*x+a,dy*y+b)});
  let k=p.join(',');ck(!seen.has(k),'group duplicate'); seen.add(k); group.push(p);
  for(let [i,j]of edges)ck(es.has(key(p[i],p[j])),'edge');
 }
 ck(group.length===288&&es.size===72,'geometry');
 // 3 twelve-bit blocks, all full group images directly (not cyclic row rotations).
 let table=new Float64Array(288*12288);
 for(let g=0;g<288;g++)for(let block=0;block<3;block++)for(let mask=1;mask<4096;mask++){
   let low=mask&-mask, i=31-Math.clz32(low), k=g*12288+block*4096;
   table[k+mask]=table[k+mask-low]+bit[group[g][block*12+i]];
 }
 let cache=new Map(), ncanon=0;
 function canonical(w){
  let c=cache.get(w);if(c!==undefined)return c;
  const a=w%4096,b=Math.floor(w/4096)%4096,d=Math.floor(w/16777216);
  let min=2**36, stabilizer=0;
  for(let k=0;k<table.length;k+=12288){let t=table[k+a]+table[k+4096+b]+table[k+8192+d];if(t<min){min=t;stabilizer=1}else if(t===min)stabilizer++;}
  ck(288%stabilizer===0,'stabilizer'); c=[min,288/stabilizer];cache.set(w,c);ncanon++;return c;
 }
 function pop(w){let n=0;while(w){n+=w%2;w=Math.floor(w/2)}return n}
 function flip(w,[i,j]){return w+(Math.floor(w/bit[i])%2?-bit[i]:bit[i])+(Math.floor(w/bit[j])%2?-bit[j]:bit[j])}
 const old=result.find(x=>x.cap===8), A=new Map(), sizes=new Map();let repaired=0;
 ck(chart.reps.length===9578&&old.Q.length===9578,'input');
 for(let i=0;i<9578;i++){
   let w=chart.reps[i], [z,s]=canonical(w);
   ck(s===chart.sizes[i]&&pop(w)===chart.ranks[i]&&!sizes.has(z),'chart');
   if(w!==z)repaired++;sizes.set(z,s);let q=BigInt(old.Q[i]);if(q)A.set(z,q);
 }
 // Count each source's destination multiplicities before weighted BigInt scatter.
 const W=new Map(), add=(z,v)=>W.set(z,(W.get(z)||0n)+v);
 let candidates=0,rankCounts={},norm=0n;
 for(let [w,q]of A){
   const s=sizes.get(w), r=pop(w);norm+=BigInt(s)*q*q;
   add(w,BigInt(s*(-108+6*r))*q);
   let mult=new Map();
   for(let edge of edges){candidates++;ck(candidates<=700000,'first cap');let [z,t]=canonical(flip(w,edge));if(sizes.has(z))ck(sizes.get(z)===t,'size');else sizes.set(z,t);mult.set(z,(mult.get(z)||0)+1)}
   for(let [z,k]of mult)add(z,-BigInt(s*k)*q);
 }
 ck(norm===BigInt(old.N),'old norm');
 let B=new Map(), zeros=0;
 for(let [z,v]of W){let s=BigInt(sizes.get(z));ck(v%s===0n,'divisibility');if(v)B.set(z,v/s);else zeros++;}
 let U=new Set([...A.keys(),...B.keys()]);
 for(let z of U){let r=pop(z);rankCounts[r]=(rankCounts[r]||0)+1}
 ck(U.size>100000&&U.size*72>7200000,'second cap did not trigger');
 return {status:'UNSCORED second union cap',candidates,A:A.size,B:B.size,union:U.size,predictedSecond:U.size*72,capExcess:U.size-100000,secondExcess:U.size*72-7200000,repaired,zeros,rankCounts,canonicalUnique:ncanon,oldNorm:String(norm),newEnergyScored:false,secondScanPerformed:false};
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs');console.log(JSON.stringify(audit(JSON.parse(fs.readFileSync('chart.json')),JSON.parse(fs.readFileSync('prior-result.json'))),null,2))}
