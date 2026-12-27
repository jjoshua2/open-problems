function verify(data){
const assert=(b,s)=>{if(!b)throw Error(s)},D=1000000000000n;
const ceil=(n,d)=>{assert(n>=0n&&d>0n,'ceil');return (n+d-1n)/d}
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c}
let edges=[];for(let y=0;y<3;y++)for(let x=0;x<6;x++){let i=y*6+x;edges.push([i,y*6+(x+1)%6]);if(y<2)edges.push([i,i+6])}
assert(edges.length===30&&new Set(edges.map(([a,b])=>Math.min(a,b)+18*Math.max(a,b))).size===30,'graph')
let masks=[];for(let i=0;i<18;i++)for(let j=i+1;j<18;j++)masks.push((1<<i)|(1<<j));
const rep=m=>{let arr=[];for(let i=0;i<18;i++)if(m>>i&1)arr.push(i);let r=Infinity;for(let dx=0;dx<6;dx++)for(let sx of [-1,1])for(let sy of [-1,1]){let p=0;for(let i of arr){let x=i%6,y=i/6|0;p|=1<<((sy===1?y:2-y)*6+((sx*x+dx+6)%6))}r=Math.min(r,p)}return r}
let reps=[...new Set(masks.map(rep))],idx=new Map(masks.map((x,i)=>[x,i]));assert(masks.length===153&&reps.length===14,'census');
let hop=masks.map(s=>edges.filter(([i,j])=>((s>>i^s>>j)&1)).map(([i,j])=>idx.get(s^(1<<i)^(1<<j))));
const U=11708293108435n,temps=[10,25,40,50,60,65,75,100,150,200,300];
assert(532942576687454311195342794024n*D>=U*45518383572364691206403303152n,'U donor'); let hopSigns=[0,0],wraps=0; for(let [a,b] of edges){let wrap=Math.abs(a-b)===5; if(wrap)wraps++; for(let m of masks){if(((m>>a^m>>b)&1)===0)continue;let lo=Math.min(a,b),hi=Math.max(a,b),mid=(1<<hi)-(1<<(lo+1)),occupied=((1<<18)-1)^m,parity=pop(occupied&mid)%2;let sign=(wrap?1:-1)*(parity?-1:1);hopSigns[sign>0?1:0]++;}}assert(wraps===3&&hopSigns[0]+hopSigns[1]===960,'AP control');let result=[];
for(let r of data){let k=r.k,local=[],seen=new Set,checks=0,links=0;assert([2,3,4].includes(k),'k');
for(let o of r.loc){let m=o.m;assert(reps.includes(m)&&!seen.has(m),'orbit');seen.add(m);let avail=[];for(let i=0;i<18;i++)if(!(m>>i&1))avail.push(i);let all=[];for(let s=0;s<1<<16;s++)if(pop(s)===k){let w=0;for(let i=0;i<16;i++)if(s>>i&1)w|=1<<avail[i];all.push(w)}let idx=new Map(all.map((x,i)=>[x,i])),q=o.q.map(BigInt);assert(q.length===all.length&&q.every(x=>x>0n),'positive q');let cap=0n;
for(let i=0;i<all.length;i++){let s=all[i],adj=[];for(let [a,b] of edges)if(!(m>>a&1)&&!(m>>b&1)&&((s>>a^s>>b)&1))adj.push(idx.get(s^(1<<a)^(1<<b)));let z=BigInt(adj.length)*q[i];for(let j of adj)z+=q[j];let c=ceil(D*z,4n*q[i]);if(c>cap)cap=c;checks++;links+=adj.length;}local.push({m,cap:String(cap)})}
assert(seen.size===14,'missing representative');let lm=new Map(local.map(z=>[z.m,BigInt(z.cap)])),q=r.holeQ.map(BigInt);assert(q.length===153&&q.every(x=>x>0n),'hole q');let cap=0n,hopcap=0n;for(let i=0;i<q.length;i++){let s=0n;for(let j of hop[i])s+=q[j];let c=ceil(D*s,q[i]);if(c>hopcap)hopcap=c;c+=lm.get(rep(masks[i]));if(c>cap)cap=c}
let gap=U-cap,dim=153*({2:120,3:560,4:1820}[k]),thermal=[];
for(let t of temps){let row={T_milli:t};if(gap>0n){// for e^x lower, fixed point downward each term and finite positive sum
let X=gap*1000n,den=D*BigInt(t),S=10n**50n,term=S,sum=S;for(let j=1;j<=160;j++){term=term*X/(den*BigInt(j));sum+=term}let w=BigInt(dim)*S;row.Pupper12=String(ceil(D*w,sum+w));row.pass99=100n*w<=sum+w
}else row.nonqualification=true;thermal.push(row)}
result.push({k,m:8-k,local,checks,links,holeLinks:hop.reduce((s,x)=>s+x.length,0),cap:String(cap),gap:String(gap),hopcap:String(hopcap),dim,thermal})}
let controls=[];assert(1414213562374n**2n>=2n*D**2n,'sqrt upper');for(let k of [2,3,4]){let cap=4n*D+2n*1414213562374n+1750000000000n*BigInt(k),g=U-cap,dim=153*({2:120,3:560,4:1820}[k]);let rows=[];for(let t of temps){if(g<=0n){rows.push({t,nonqual:true});continue}let X=g*1000n,den=D*BigInt(t),S=10n**50n,term=S,sum=S;for(let j=1;j<=160;j++){term=term*X/(den*BigInt(j));sum+=term}let w=BigInt(dim)*S;rows.push({t,P:String(ceil(D*w,sum+w)),pass:100n*w<=sum+w})}controls.push({k,cap:String(cap),g:String(g),rows})}return {result,controls,wraps,hopSigns}}
const fs=require('fs');console.log(JSON.stringify(verify(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2));