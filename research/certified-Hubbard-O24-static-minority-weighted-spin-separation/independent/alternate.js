function audit(trial,F,summary){
const S=1000000n,T=10n**12n,pc=x=>{let n=0;while(x){x&=x-1;n++}return n},gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){let x=a%b;a=b;b=x}return a},floor=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ceil=(a,b)=>-floor(-a,b);
function combos(n,k){let out=[];function go(i,left,x){if(!left){out.push(x);return}for(let j=i;j<=n-left;j++)go(j+1,left-1,x|1<<j)}go(0,k,0);return out.sort((a,b)=>a-b)}
function car(x,i,j){if(!(x&(1<<j))||x&(1<<i))return null;let e=pc(x&((1<<j)-1))%2?-1:1;x^=1<<j;e*=pc(x&((1<<i)-1))%2?-1:1;return[x|(1<<i),e]}
let up=combos(6,3),dn=combos(6,2),basis=up.flatMap(u=>dn.map(d=>u|(d<<6))),ix=new Map(basis.map((x,i)=>[x,i])),q=trial.q.map(BigInt),N=0n,H=0n,trialLinks=0;
for(let i=0;i<basis.length;i++){let a=basis[i],v=q[i];if(v<=0n)throw Error('trial q');N+=v*v;H+=8n*BigInt(pc((a&63)&(a>>6)))*v*v;for(let s of [0,6])for(let j=0;j<5;j++)for(let e of [0,1]){let c=car(a,s+j+e,s+j+1-e);if(c){if(c[1]!==1)throw Error('trial CAR');H-=v*q[ix.get(c[0])];trialLinks++}}}
if(String(N)!==trial.den||String(H)!==trial.num||q.length!==300)throw Error('trial moments');
let U=ceil(4n*H*T,N);
// Literal rational LDL pivots: p_i=(diag-x)-1/p_{i-1}; numerator and denominator reduced for independent exact sign. Abort on zero as in author and use conservative preceding grid point.
function inertia(mask,x){let a=1n,b=1n,n=0;for(let i=0;i<24;i++){let D=8n*S*BigInt((mask>>i)&1)-BigInt(x);let p=i===0?D:D*a-S*b,r=i===0?S:S*a;if(!p||!r)return null;if(r<0n){p=-p;r=-r}if(p<0n)n++;let g=gcd(p,r);a=p/g;b=r/g}return n}
function floatInertia(mask,x){let d=0,n=0;for(let i=0;i<24;i++){d=8*((mask>>i)&1)-x-(i?1/d:0);if(d===0)d=-Number.EPSILON;if(d<0)n++}return n}
let points=0,zeros=0,checks=0;
function eFloor(mask,k){let lo=-2000001,hi=10000001;while(hi-lo>1){let mid=(lo+hi)>>1;if(floatInertia(mask,mid/1e6)<k)lo=mid;else hi=mid}
let c=inertia(mask,lo);checks++;while(c===null||c>=k){if(c===null)zeros++;lo--;c=inertia(mask,lo);checks++}
let h=inertia(mask,lo+1);checks++;if(h!==null&&h<k)throw Error('left grid not maximal');points++;return lo}
let rows=[];for(let f of F){let m=f.m,b=combos(24,m),ids=new Map(b.map((x,i)=>[x,i])),v=f.q.map(BigInt),diag=b.map(x=>{let sum=0;for(let k=1;k<=20-m;k++)sum+=eFloor(x,k);return sum});if(diag.some((x,i)=>x!==f.diag[i])||diag.length!==f.rows)throw Error('fiber floor');
let links=0,minN=null,minD=1n,unw=Infinity,Rn=0n,Rd=0n,worst=-1;for(let i=0;i<b.length;i++){let x=b[i],a=v[i],neighbors=[];if(a<=0n)throw Error('q');for(let j=0;j<23;j++)for(let e of [0,1]){let c=car(x,j+e,j+1-e);if(c){if(c[1]!==1)throw Error('CAR');neighbors.push(ids.get(c[0]))}}links+=neighbors.length;
let r=BigInt(diag[i])*a-S*neighbors.reduce((z,j)=>z+v[j],0n);if(minN===null||r*minD<minN*a){minN=r;minD=a;worst=i}unw=Math.min(unw,diag[i]-1e6*neighbors.length);Rn+=a*r;Rd+=a*a}
if(String(minN)!==f.num||String(minD)!==f.den||unw!==f.unw||links!==f.links||worst!==f.worst)throw Error('residual');let L=floor(minN*T,S*minD),Ucmp=ceil(Rn*T,S*Rd),unweighted=BigInt(unw)*T/S,free=0;for(let k=1;k<=20-m;k++)free+=eFloor(0,k);for(let k=1;k<=m;k++)free+=eFloor(0,k);
let row={m,rows:b.length,links,diag,unw,weightedNumerator:String(minN),weightedDenominator:String(minD),L:String(L),U:String(U),gap:String(L-U),unweighted:String(unweighted-U),free,surrogateU:String(Ucmp),surrogateNum:String(Rn),surrogateDen:String(Rd),weightedGain:String(L-unweighted)};let s=summary.find(a=>a.m===m);for(let k of Object.keys(s))if(row[k]!==s[k])throw Error(k+' '+row[k]+' '+s[k]);rows.push(row)}
return{trial:{rows:basis.length,links:trialLinks,H:String(H),N:String(N),U:String(U)},points,checks,zeros,rows};}
if(typeof module!=='undefined')module.exports=audit;
