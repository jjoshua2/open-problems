function exactObstruction(c){const S=10n**12n,ceil=(a,b)=>a<0n?-((-a)/b):(a+b-1n)/b,pop=x=>{let n=0;for(;x;x&=x-1)n++;return n},U=-194921700806017n;const out=[];
function forbidden(u,d,n,kind){let ct=i=>(u>>i&1)+(d>>i&1);for(let j=0;j+3<n;j++){let [a,b,e,f]=[ct(j),ct(j+1),ct(j+2),ct(j+3)];if(kind==="aligned"?a===e&&b===f&&a+b===2&&a!==1:a+b===2&&a!==1&&e+f===2&&e!==1)return true;}return false;}
for(let r of c.rows){let n=r.n,m=c.m,mask=(1<<n)-1,den=20n*BigInt(m),q=new Map(r.support.map(([x,v])=>[x,BigInt(v)]));if(q.size!==r.support.length||q.size===0||[...q.values()].some(x=>x<=0n))throw Error("support");
let N=0n,H=0n,links=0;for(let [x,v] of q){let u=x&mask,d=x>>n;if(pop(u)!==r.sector[0]||pop(d)!==r.sector[1]||forbidden(u,d,n,c.kind))throw Error("sector/event");
let complement=((~x)&((1<<(2*n))-1));if(forbidden(complement&mask,complement>>n,n,c.kind))throw Error("PH event");
let term=-27n*BigInt(m-1)*BigInt(4*pop(u&d)-2*(pop(u)+pop(d))+n);let uu=(~u)&mask,dd=(~d)&mask,ph=-27n*BigInt(m-1)*BigInt(4*pop(uu&dd)-2*(pop(uu)+pop(dd))+n);if(term!==ph)throw Error("PH diag");
N+=v*v;H+=v*v*term;for(let i=0;i<n-1;i++)for(let s=0;s<2;s++)if(((x>>(i+s*n))^(x>>(i+1+s*n)))&1){let a=i+s*n,from=x&(1<<a)?a:a+1,to=from===a?a+1:a,rm=x^(1<<from),sign=(-1)**(pop(x&((1<<from)-1))+pop(rm&((1<<to)-1)));if(sign!==1)throw Error("CAR");let y=rm^(1<<to);if(q.has(y)){H-=den*v*q.get(y);links++;}}}
out.push({n,sector:r.sector,support:q.size,linksDirected:links,N:String(N),Hnum:String(H),den:String(den*N),rayleighUpper12:String(ceil(H*S,den*N))});}
let numerator=-145600000000000n*BigInt(c.m-1)+BigInt(33-c.m)*BigInt(out[c.m-1].rayleighUpper12)+2n*out.slice(0,c.m-1).reduce((s,r)=>s+BigInt(r.rayleighUpper12),0n),cap=ceil(numerator,BigInt(c.m-1)),sites=Array(32).fill(0),bonds=Array(31).fill(0),events=Array(29).fill(0);
for(let start=1-c.m;start<32;start++){let a=Math.max(0,start),b=Math.min(32,start+c.m);for(let i=a;i<b;i++)sites[i]++;for(let i=a;i<b-1;i++)bonds[i]++;for(let i=a;i<b-3;i++)events[i]++;}
if(sites.some(x=>x!==c.m)||bonds.some(x=>x!==c.m-1)||events.some(x=>x!==c.m-3)||cap>=U)throw Error("family obstruction");
return {m:c.m,kind:c.kind,local:out,cover:[c.m,c.m-1,c.m-3],ceiling12:String(cap),upper12:String(U),shortfall12:String(U-cap)};
}
const fs=require('node:fs');let a=JSON.parse(fs.readFileSync(process.argv[2]||'witnesses.json'));console.log(JSON.stringify(a.map(exactObstruction),null,2));
