function verify(rows){
let pc=x=>{let n=0;for(;x;x&=x-1)n++;return n},q=new Map,edges=[],A=0,maps=[];for(let x=0;x<4;x++)for(let y=0;y<4;y++){let i=4*x+y;if((x+y)%2===0)A|=1<<i;edges.push([i,4*((x+1)%4)+y],[i,4*x+(y+1)%4])}
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let g=0;g<8;g++){let P=[];for(let x=0;x<4;x++)for(let y=0;y<4;y++){let u=g&1?-x:x,v=g&2?-y:y;if(g&4)[u,v]=[v,u];P.push(4*((u+a+8)%4)+(v+b+8)%4)}maps.push({P,flip:(a+b)%2})}
for(let[m,c,k]of rows){let orb=new Set;for(let {P,flip}of maps){let w=0;for(let i=0;i<16;i++)if(m>>i&1)w|=1<<P[i];if(flip)w^=65535;orb.add(w)}if(orb.size!==k||Math.min(...orb)!==m||BigInt(c)<0n)throw Error('orbit');for(let w of orb){if(pc(w)!==8||q.has(w))throw Error('cover');q.set(w,BigInt(c))}}
if(q.size!==12870)throw Error('rank');let nn=0n,H=0n,M=0n;for(let [m,c]of q){nn+=c*c;M+=BigInt(2*pc(m&A)-8)*c*c;for(let [a,b]of edges){let d=((m>>a)^(m>>b))&1;H+=BigInt(d?-1:1)*c*c;if(d){let w=m^(1<<a)^(1<<b);if(w>m)H-=4n*c*q.get(w)}}}
let E=[H,64n*nn],mag=[M,16n*nn],lb=[-673596411n,1000000000n],b=[373433n,10000000n];
if(E[0]*lb[1]>=lb[0]*E[1]||mag[0]<=0n||mag[0]**2n*b[1]<=3n*b[0]*mag[1]**2n)throw Error('obstruction');
let gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a},rat=(a,b)=>{let g=gcd(a,b);return [String(a/g),String(b/g)]};
return{orbits:rows.length,rank:q.size,nonzero:[...q.values()].filter(x=>x!==0n).length,bonds:edges.length,norm:String(nn),rawH4:String(H),rawM:String(M),E:rat(...E),mag:rat(...mag),magSquaredThird:rat(mag[0]**2n,3n*mag[1]**2n),energyLtAuditedLower:true,magGtPending:true}
}