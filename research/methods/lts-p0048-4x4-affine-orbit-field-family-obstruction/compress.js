function witness(full){
let N=16,L=4,pc=x=>{let n=0;while(x){x&=x-1;n++}return n},words=Array.from({length:65536},(_,i)=>i).filter(x=>pc(x)===8),ix=new Int32Array(65536).fill(-1);words.forEach((w,i)=>ix[w]=i);
let maps=[];for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let g=0;g<8;g++){let P=[];for(let x=0;x<4;x++)for(let y=0;y<4;y++){let u=g&1?-x:x,v=g&2?-y:y;if(g&4)[u,v]=[v,u];P.push(4*((u+a+8)%4)+(v+b+8)%4)}maps.push({P,flip:(a+b)%2})}
let rep=new Int32Array(65536).fill(-1),rows=[];for(let m of words){if(rep[m]>=0)continue;let orb=new Set;for(let {P,flip}of maps){let w=0;for(let i=0;i<16;i++)if(m>>i&1)w|=1<<P[i];if(flip)w^=65535;orb.add(w)}let r=Math.min(...orb);if(r!==m)throw Error('orbit');let q=BigInt(Math.round([...orb].reduce((s,w)=>s+full[ix[w]],0)/orb.size/1000));for(let w of orb){if(rep[w]>=0)throw Error('overlap');rep[w]=m}rows.push([m,String(q),orb.size])}
return rows
}