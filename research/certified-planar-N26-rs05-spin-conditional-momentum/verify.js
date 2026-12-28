function n26(){
const S=10n**24n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),pi=3141592653589793238462643n,N=26n,k=fl(8n*pi,N),a=fl(9n*k,10n),b=fl(-114669529n*10n*S,23750000n),v=fl(-8749n*2n*N*S,7875n),U=19769206909583n*10n**12n;
let tang=[],maxUsed=-Infinity,guard=Infinity;
for(let x=-8;x<=8;x++)for(let y=-8;y<=8;y++){let t=[];for(let i=-6;i<=6;i++)for(let j=-6;j<=6;j++)t.push(4*(i*i+j*j)-x*i-y*j);t.sort((a,b)=>a-b);let outside=4*49-8*7-4; // completed square separately other coord min >= -4, for |i|>=7 4i²−8|i| increasing
if(t[25]>=outside)throw Error("grid");maxUsed=Math.max(maxUsed,t[25]);guard=Math.min(guard,outside-t[25]);let pref=[0];for(let z of t.slice(0,26))pref.push(pref.at(-1)+z);tang.push({x,y,pref})}
let rows=[];for(let M=0;M<=13;M++){let K0=tang.find(t=>!t.x&&!t.y).pref[13+M]/4+tang.find(t=>!t.x&&!t.y).pref[13-M]/4,keep=[[],[]],floor0=[a*BigInt(K0)+b,k*BigInt(K0)+v];
for(let x=-13;x<=13;x++)for(let y=-13;y<=13;y++){let K=K0;for(let t of tang){let p=t.pref[13+M]+t.pref[13-M]+t.x*x+t.y*y;K=Math.max(K,Math.ceil(p/4))}K+=(K-x-y)&1;let floors=[a*BigInt(K)+b,k*BigInt(K)+v];for(let i=0;i<2;i++)if(floors[i]<=U)keep[i].push([x,y,K])}
let stats=keep.map(list=>({count:list.length,maxP2:list.length?Math.max(...list.map(x=>x[0]*x[0]+x[1]*x[1])):null,stars:new Set(list.map(([x,y])=>[Math.abs(x),Math.abs(y)].sort((a,b)=>b-a).join(","))).size,list}));rows.push({M,K0,floor0:floor0.map(z=>String(z)),margin:floor0.map(z=>String(z-U)),stats})}
return JSON.parse(JSON.stringify({k,a,b,v,U,tang,maxUsed,guard,rows},(k,v)=>typeof v==="bigint"?String(v):v))}

console.log(JSON.stringify(n26(),null,2));