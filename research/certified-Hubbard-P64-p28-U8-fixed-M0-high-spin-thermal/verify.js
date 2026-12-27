'use strict';
function hubHist(){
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
let h=hubHist(),Ts=["5000000000","10000000000","15000000000","20000000000","25000000000","30000000000","40000000000","50000000000","75000000000","100000000000","150000000000","200000000000","250000000000","500000000000"],r=tails(h,Ts);console.log(JSON.stringify({hist:h,tails:r},null,2));