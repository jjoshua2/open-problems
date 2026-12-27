
function localAlt(priorChecker,rows,src){
let qs=JSON.parse(priorChecker.slice(priorChecker.indexOf("const q=")+8,priorChecker.indexOf(";const D="))),S=10n**12n,pop=n=>{let c=0;while(n){c++;n&=n-1}return c},fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),edges=[[0,1],[0,2],[1,3],[2,3]],hop=new Set(edges.flatMap(([a,b])=>[String((1<<a)|(1<<b)),String((1<<(a+4))|(1<<(b+4)))])),min=null,n=0,links=0,out=[];
for(let t of qs){let states=[];for(let u=0;u<16;u++)if(pop(u)===t.a)for(let d=0;d<16;d++)if(pop(d)===t.b)states.push(u|(d<<4));let q=t.q.map(BigInt),lo=null,c=0;if(q.length!==states.length||q.some(x=>x<=0n))throw Error("q");
for(let i=0;i<states.length;i++){let x=states[i],z=states.reduce((s,y,j)=>s+(hop.has(String(x^y))?q[j]:0n),0n);c+=states.filter(y=>hop.has(String(x^y))).length;let l=fl(S*(4n*BigInt(pop((x&15)&(x>>4)))*q[i]-z),q[i]);if(lo===null||l<lo)lo=l}if(String(lo)!==t.lo||c!==t.links)throw Error("local");let shifted=lo-2n*S*BigInt(t.a)-387n*S*BigInt(t.b)/2000n;if(min===null||shifted<min)min=shifted;out.push({a:t.a,b:t.b,lo:String(lo),shifted:String(shifted),links:c});n+=states.length;links+=c}
if(min!==-8n*S||links!==1024||n!==256)throw Error("floor");let sites=Array(64).fill(0),bonds=new Map;for(let x=0;x<8;x++)for(let y=0;y<8;y++){let A=[8*y+x,8*y+(x+1)%8,8*((y+1)%8)+x,8*((y+1)%8)+(x+1)%8];for(let i of A)sites[i]++;for(let [a,b]of edges){let k=[A[a],A[b]].sort((a,b)=>a-b).join(",");bonds.set(k,(bonds.get(k)||0)+1)}}if(sites.some(x=>x!==4)||bonds.size!==128||[...bonds.values()].some(x=>x!==2))throw Error("physical cover");
let [num,den]=src.rawPerSite.map(BigInt),U=BigInt(src.U);if(num*10n**8n>-69149573n*den||64n*(-69149573n)*S/10n**8n!==U)throw Error("MPS");
let floors=[];for(let m=0;m<=28;m++){let L=32n*min+4n*S*BigInt(28+m)+387n*S*BigInt(28-m)/1000n;if(String(L)!==rows[m].L)throw Error("rank floor");floors.push(String(L))}
return {n,links,min:String(min),U:String(U),sites:sites.length,bonds:bonds.size,local:out,floors,MPSMargin:String(-69149573n*den-num*10n**8n)}
}
function spectrumAlt(expected){
let c=j=>{j=(j%8+8)%8;if(j===0)return[2,0];if(j===4)return[-2,0];if(j===2||j===6)return[0,0];return[0,j===1||j===7?1:-1]},waves=[],groups=new Map;for(let k=0;k<64;k++){let a=c(k%8),b=c(k>>3),e=[-a[0]-b[0],-a[1]-b[1]];waves.push(e);let key=String(e);groups.set(key,(groups.get(key)||0)+1)}
if(waves.reduce((s,x)=>[s[0]+x[0],s[1]+x[1]],[0,0]).some(Boolean)||[...groups].some(([k,n])=>groups.get(k.split(",").map(x=>-Number(x)).join(","))!==n)||JSON.stringify([...groups].sort())!==JSON.stringify(expected.groups))throw Error("spectrum");
let dp=Array.from({length:13},()=>new Map);dp[0].set("0,0",1n);let choose=(n,k)=>{let q=1n;for(let i=1;i<=k;i++)q=q*BigInt(n-i+1)/BigInt(i);return q},checks=0;
for(let i=0;i<64;i++){let e=waves[i];for(let k=Math.min(12,i+1);k>=1;k--)for(let [z,n]of dp[k-1]){let [a,b]=z.split(",").map(Number),key=(a+e[0])+","+(b+e[1]);dp[k].set(key,(dp[k].get(key)||0n)+n)}for(let k=0;k<=Math.min(12,i+1);k++){if([...dp[k].values()].reduce((s,x)=>s+x,0n)!==choose(i+1,k))throw Error("rank count");checks++}}
if(JSON.stringify(dp.map(x=>x.size))!==JSON.stringify(expected.rankBins))throw Error("bins");
let hist=[];for(let m=24;m<=28;m++){let h=36-m,d=28-m,p=new Map;for(let [s,c]of dp[h]){let [a,b]=s.split(",").map(Number);for(let [z,n]of dp[d]){let [x,y]=z.split(",").map(Number),k=(x-a)+","+(y-b);p.set(k,(p.get(k)||0n)+c*n)}}let rows=[...p].map(([k,n])=>{let [a,b]=k.split(",").map(Number);return{a,b,count:String(n)}}).sort((a,b)=>a.a-b.a||a.b-b.b),D=choose(64,h)*choose(64,d),out={m,holes:h,down:d,D:String(D),rows};if(JSON.stringify(out)!==JSON.stringify(expected.hist[m-24])||[...p.values()].reduce((s,x)=>s+x,0n)!==D)throw Error("hist");hist.push(out)}return{waves,groups:[...groups].sort(),rankBins:dp.map(x=>x.size),checks,hist}
}
function tailsAlt(hist,src,expected,local){
const S=10n**60n,A=10n**45n,Tscale=10n**12n,U=BigInt(src.U),low=1414213562373n,high=1414213562374n,ce=(n,d)=>(n+d-1n)/d;
if(low*low>2n*Tscale*Tscale||high*high<2n*Tscale*Tscale)throw Error("sqrt2");
function ex(g,t){if(g<0n)throw Error("gap");if(!g)return S;if(g>=200n*t)return 1n;let p=1n,h=0;while(g*16n>t*p){p*=2n;h++}let y=g*S/(t*p),l=S,u=S,z=S;for(let j=1n;j<=20n;j++){l=l*y/(S*j);u=ce(u*y,S*j);z+=j%2n?-l:u}for(let i=0;i<h;i++)z=ce(z*z,S);return z>S?S:z}
let out=[],comparisons=0,tighter=0,equalDisplay=true,nonqual=0;
for(let x of hist.hist){let m=x.m,D=BigInt(x.D),L=BigInt(local.floors[m]),rad=x.rows.map(z=>({E:BigInt(z.a)*Tscale+BigInt(z.b)*(z.b>=0?low:high),c:BigInt(z.count)})),K=rad.reduce((a,b)=>a<b.E?a:b.E,rad[0].E),min=K>L?K:L,clip=rad.filter(z=>z.E<L),clipD=clip.reduce((a,b)=>a+b.c,0n),e=expected.out[m-24];if(String(K)!==e.K||String(L)!==e.L||String(min-U)!==e.gap||clip.length!==e.clippedBins||String(clipD)!==e.clippedD||D!==BigInt(e.D))throw Error("scope");
let rows=[];for(let [i,T]of src.Ts.entries()){let t=BigInt(T),r=e.rows[i];if(r.T!==T)throw Error("T");if(min<=U){if(r.qualified)throw Error("nonqual");rows.push({T,qualified:false});nonqual++;continue}
let cache=new Map,get=g=>{let key=String(g);if(!cache.has(key))cache.set(key,ex(g,t));return cache.get(key)},B={localDim:L>U?D*get(L-U):null,freeDim:K>U?D*get(K-U):null,freeTrace:K>U?rad.reduce((s,z)=>s+z.c*get(z.E-U),0n):null,clipTrace:rad.reduce((s,z)=>s+z.c*get((z.E>L?z.E:L)-U),0n)};B.best=Object.values(B).filter(x=>x!==null).reduce((a,b)=>a<b?a:b);let P={};if(!r.qualified)throw Error("qual");for(let [key,b]of Object.entries(B)){if(b===null){if(r.B[key]!==null)throw Error("control");P[key]=null;continue};if(b*A>BigInt(r.B[key])*S)throw Error("looser");if(b*A<BigInt(r.B[key])*S)tighter++;let z=ce(b*Tscale,S+b);if(z>BigInt(r.P[key]))throw Error("probability");P[key]=String(z);if(P[key]!==r.P[key])equalDisplay=false;comparisons++}rows.push({T,qualified:true,B:Object.fromEntries(Object.entries(B).map(([k,b])=>[k,b===null?null:String(b)])),P,authorP:r.P})}
out.push({m,K:String(K),L:String(L),gap:String(min-U),D:String(D),bins:rad.length,clippedBins:clip.length,clippedD:String(clipD),rows})}
return {S:String(S),comparisons,tighter,equalDisplay,nonqual,out}
}function hubHist(){
let cos=[[2,0],[0,1],[0,0],[0,-1],[-2,0],[0,-1],[0,0],[0,1]],groups=new Map;for(let x of cos)for(let y of cos){let a=-x[0]-y[0],b=-x[1]-y[1],key=a+','+b;groups.set(key,(groups.get(key)||0)+1)}
for(let [k,n]of groups){let [a,b]=k.split(',').map(Number);if(groups.get(-a+','+-b)!==n)throw Error('bipartite');}if([...groups.values()].reduce((s,x)=>s+x,0)!==64)throw Error('geometry');
let choose=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z};let dp=Array.from({length:13},()=>new Map);dp[0].set("0,0",1n);
for(let [key,m]of groups){let [a,b]=key.split(',').map(Number),next=Array.from({length:13},()=>new Map);for(let k=0;k<=12;k++)for(let [s,c]of dp[k]){let [x,y]=s.split(',').map(Number);for(let j=0;j<=Math.min(m,12-k);j++){let z=(x+j*a)+','+(y+j*b),d=c*choose(m,j),p=next[k+j];p.set(z,(p.get(z)||0n)+d)}}dp=next}
for(let k=0;k<=12;k++)if([...dp[k].values()].reduce((s,x)=>s+x,0n)!==choose(64,k))throw Error('rank count');
let hist=[];for(let m=24;m<=28;m++){let holes=64-(28+m),down=28-m,p=new Map;for(let [s,c]of dp[holes])for(let [t,d]of dp[down]){let [a,b]=s.split(',').map(Number),[x,y]=t.split(',').map(Number),k=(x-a)+','+(y-b);p.set(k,(p.get(k)||0n)+c*d)}let D=choose(64,holes)*choose(64,down);if([...p.values()].reduce((s,x)=>s+x,0n)!==D)throw Error('convolution');let rows=[...p].map(([k,n])=>{let [a,b]=k.split(',').map(Number);return{a,b,count:String(n)}});rows.sort((x,y)=>x.a-y.a||x.b-y.b);hist.push({m,holes,down,D:String(D),rows})}
return{groups:[...groups].sort(),rankBins:dp.map(x=>x.size),hist}
}
function tails(h,Ts){
let S=10n**45n,Tscale=10n**12n,U=-44255726720000n,lo=1414213562373n,hi=1414213562374n,ceil=(a,b)=>(a+b-1n)/b;if(lo*lo>2n*Tscale*Tscale||hi*hi<2n*Tscale*Tscale)throw Error('sqrt2');
function ex(g,t){if(g<0n)throw Error('negative gap');if(!g)return S;if(g>=150n*t)return 1n;let x=g*S/t,k=0;while(x>S){x/=2n;k++}let term=S,sum=S;for(let j=1n;j<=24n;j++){term=term*x/(S*j);sum+=term}let e=ceil(S*S,sum);for(let i=0;i<k;i++)e=ceil(e*e,S);return e>S?S:e}
let out=[];
for(let x of h.hist){let m=BigInt(x.m),D=BigInt(x.D),L=(-256n+4n*(28n+m))*Tscale+387000000000n*(28n-m),rad=x.rows.map(y=>({E:BigInt(y.a)*Tscale+BigInt(y.b)*(y.b>=0?lo:hi),c:BigInt(y.count)})),K=rad.reduce((a,b)=>a<b.E?a:b.E,rad[0].E),min=K>L?K:L,clip=rad.reduce((s,r)=>s+(r.E<L?r.c:0n),0n),nclip=rad.filter(r=>r.E<L).length,rows=[];
for(let t of Ts.map(BigInt)){if(min<=U){rows.push({T:String(t),qualified:false});continue}
 let local=L>U?D*ex(L-U,t):null,freeDim=K>U?D*ex(K-U,t):null,freeTrace=0n,clipTrace=0n,freeOk=K>U;
 for(let r of rad){if(freeOk)freeTrace+=r.c*ex(r.E-U,t);clipTrace+=r.c*ex((r.E>L?r.E:L)-U,t)}
 let best=clipTrace;for(let b of [local,freeDim,freeOk?freeTrace:null])if(b!==null&&b<best)best=b;let p=b=>b===null?null:String(ceil(b*Tscale,S+b));
 rows.push({T:String(t),qualified:true,B:{localDim:local===null?null:String(local),freeDim:freeDim===null?null:String(freeDim),freeTrace:freeOk?String(freeTrace):null,clipTrace:String(clipTrace),best:String(best)},P:{localDim:p(local),freeDim:p(freeDim),freeTrace:freeOk?p(freeTrace):null,clipTrace:p(clipTrace),best:p(best)}})
}
out.push({m:x.m,K:String(K),L:String(L),gap:String(min-U),D:x.D,bins:rad.length,clippedBins:nclip,clippedD:String(clip),rows})}
return{S:String(S),U:String(U),out}
}

const fs=require("node:fs"),crypto=require("node:crypto");function read(p,h,json=true){let b=fs.readFileSync(p);if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==h)throw Error("SHA "+p);return json?JSON.parse(b):b.toString("utf8")}
let s=read("source.json","6d92e9a793ddab22fc96f07c6836aad9137f1626"),e=read("rows.json","791a1c96d66e8ce7004e0bf334742fe3c32c5ba8"),prior=read("prior-rows.json","8d52d7cdd18f1e99c1e0ff622457cc5c60ca920b"),priorChecker=read("prior-checker.js","186b035c1c2f6c8c7bea66bf19e09691e0f0ccff",false),local=localAlt(priorChecker,prior,s),hist=spectrumAlt(e.hist),original={hist:hubHist(),tails:tails(hubHist(),s.Ts)};if(JSON.stringify(original)!==JSON.stringify(e))throw Error("original replay");console.log(JSON.stringify({local,hist,original,tails:tailsAlt(hist,s,e.tails,local)},null,2));