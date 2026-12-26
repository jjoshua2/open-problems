function independentRayleigh(w){
 let q=w.q.map(BigInt),s=w.s,pc=x=>{let c=0;while(x){x&=x-1;c++}return c},b=Array.from({length:1<<15},(_,x)=>x).filter(x=>pc(x)===7);if(JSON.stringify(b)!==JSON.stringify(s)||!w.q.every(Number.isSafeInteger))throw Error("basis");let ix=new Map(b.map((x,i)=>[x,i])),norm=q.reduce((s,x)=>s+x*x,0n),pairs=w.groups.flatMap(x=>x),set=new Set(pairs.map(e=>e.slice().sort((a,b)=>a-b).join(",")));if(pairs.length!==30||set.size!==30)throw Error("pairs");
 let G=w.groups.map(e=>e.reduce((a,[u,v])=>{let p=0n;for(let i=0;i<b.length;i++){let x=b[i],y=(x>>u&1)===(x>>v&1)?x:x^(1<<u)^(1<<v);p+=q[i]*q[ix.get(y)]}return a+2n*p-norm},0n));
 let rows=[];for(let weights of [w.ints,Array(15).fill(1000)]){let n=G.reduce((s,v,i)=>s+v*BigInt(weights[i]),0n),d=40000n*norm;if(n*1000n>=-541n*d)throw Error("not strict");rows.push({num:String(n),den:String(d),strict:true})}
 return {norm:String(norm),G:G.map(String),rows};
}