function run(){
const Q=1000000000n,S=1000000000000n;let results=[];
for(const L of [40,160,640,2560,10240,40960]){
let V=BigInt(L)**2n,H=0n;for(let m=1;m<L/2;m++)H+=Q/BigInt(m);
for(const [pn,pd] of [[1n,4n],[1n,2n]])for(const [tn,td] of [[1n,10n],[1n,2n],[1n,1n],[2n,1n],[4n,1n],[8n,1n],[16n,1n]]){
if(V*pn%pd)throw Error("population");let N=V*pn/pd,c=V-2n*N+2n;
let baseN=N*(V-N+1n),baseD=V*V,base=(baseN*S+baseD-1n)/baseD,best=base,winR=0;
let h=H;for(let r=1;r<=Math.min(64,L/2-1);r++){let R=BigInt(r)**2n;
// α x² − B x − C ≥0 => cap, integer positive common denominator 10td Q R V²
let A=tn*(4n*h*R+Q)*V*V,B=(10n*td*Q*R*V+tn*Q*N)*V,C=10n*td*Q*R*(c>0n?c:0n)*N/V; 
// correction C normalized: c N/V^3, so common denominator V³; use A,B times V, C numerator 10tdQR cN.
A*=V;B*=V;C=10n*td*Q*R*(c>0n?c:0n)*N;
function f(x){return A*x*x-B*x*S-C*S*S}
let lo=0n,hi=S+1n;if(f(hi)>=0n){while(hi-lo>1n){let z=(hi+lo)/2n;if(f(z)>=0n)hi=z;else lo=z}if(hi<best){best=hi;winR=r}}
h-=Q/BigInt(r)}
results.push({L,p:String(pn)+"/"+String(pd),T:String(tn)+"/"+String(td),baseline:String(base),cap:String(best),r:winR,strict:best<base})}}
return results} 
console.log(JSON.stringify(run()));
