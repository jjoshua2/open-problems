function seedAudit(chunks,tileEdges){
 let entries=chunks.flat(),q=new Map(),G=0n,E=0n,pop=m=>{let p=0;for(;m;m&=m-1)p++;return p};for(let [m,v] of entries){if(pop(m)!==9||!Number.isSafeInteger(v)||q.has(m))throw Error("seed");q.set(m,BigInt(v))}
 if(q.size!==48620)throw Error("rank");for(let [m,v] of q){if(q.get(m^262143)!==-v)throw Error("parity");G+=v*v;for(let [i,j] of tileEdges){let x=(m>>i&1)===(m>>j&1);E+=(x?1n:-1n)*v*v;if(!x){let other=q.get(m^(1<<i)^(1<<j));if(other===undefined)throw Error("rank closed");E+=2n*v*other}}}
 return {states:q.size,G:String(G),E:String(E),parity:"odd",bonds:tileEdges.length};
}