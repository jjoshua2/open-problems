function checkHH(q,author){
const T=10n**12n,G=524404424085n,den=T*T,c=2n*G*G,u=4n*G*G-den/40n,U=-59071617119300n,floor=(x,y)=>x<0n?-((-x+y-1n)/y):x/y,ceil=(x,y)=>-floor(-x,y),min=(a,b)=>a<b?a:b;
function pc(a){let s=0;for(;a;a>>=1)s+=a&1;return s}
function car(mask,i,j){if(!((mask>>j)&1)||((mask>>i)&1))return null;let sign=(-1)**pc(mask&((1<<j)-1)),b=mask^(1<<j);sign*=(-1)**pc(b&((1<<i)-1));return[sign,b|(1<<i)]}
let coverage=Array(32).fill(0),bonds=Array(31).fill(0),mult=Array(7).fill(0);for(let a=-5;a<=31;a++){let l=Math.max(0,a),h=Math.min(31,a+5);mult[h-l+1]++;for(let i=l;i<=h;i++){coverage[i]++;if(i<h)bonds[i]++}}if(coverage.some(x=>x!==6)||bonds.some(x=>x!==5)||String(mult)!=="0,2,2,2,2,2,27")throw Error("coverage");
let all=[],totalStates=0,totalEdges=0;for(let w of q){let k=w.k,n=1<<k,D=n*n,mins=new Map(),edges=0;for(let a=0;a<n;a++)for(let b=0;b<n;b++){let i=a+b*n,combined=a+b*n,qi=BigInt(w.q[i]);if(qi<=0n)throw Error("q");let hop=0n;for(let spin=0;spin<=1;spin++)for(let p=0;p<k-1;p++)for(let zz=0;zz<2;zz++){let j=p+spin*k+zz,z=p+spin*k+1-zz,move=car(combined,j,z);if(move){if(move[0]!==1)throw Error("CAR");hop+=BigInt(w.q[move[1]]);edges++}}let z=floor(5n*u*BigInt(pc(a&b))*qi-6n*den*hop,5n*T*qi),key=pc(a)+","+pc(b);if(!mins.has(key)||z<mins.get(key))mins.set(key,z)}
if(edges!==w.edges||D!==w.states)throw Error("census");for(let b of w.by)if(String(mins.get(b.key))!==b.min)throw Error("min");all.push(mins);totalStates+=D;totalEdges+=edges}
let results=[];for(let m=0;m<=16;m++){let p=16-m,best=null;for(let a=-4;a<=4;a++){let mu=BigInt(a)*T/4n,sum=0n;for(let k=1;k<=6;k++){let z=null;for(let [key,v] of all[k-1]){let N=key.split(",").map(Number).reduce((s,x)=>s+x);let c=v-mu*BigInt(N);z=z===null?c:min(z,c)}sum+=BigInt(mult[k])*z}let E=floor(sum,6n)+2n*BigInt(p)*mu-ceil(u*BigInt(p)+32n*c,T);if(best===null||E>best.L)best={L:E,mu:a/4}}
if(String(best.L)!==author.rows[m].L||best.mu!==author.rows[m].mu)throw Error("row");results.push({m,p,L:String(best.L),mu:best.mu,gap:String(best.L-U)})}
const R=10n**50n;function atan(q){let l=0n,h=0n;for(let i=0;i<120;i++){let b=BigInt(2*i+1)*BigInt(q)**BigInt(2*i+1),a=floor(R,b),z=ceil(R,b);if(i%2){l-=z;h-=a}else{l+=a;h+=z}}h+=ceil(R,241n*BigInt(q)**241n);return[l,h]}
let [a,b]=atan(5),[x,y]=atan(239),pl=16n*a-4n*y,ph=16n*b-4n*x;function cosU(k){let z=floor(pl*BigInt(k),33n),s=0n,f=1n;for(let j=0;j<=20;j++){if(j)f*=BigInt(2*j*(2*j-1));let a=z**BigInt(2*j)*R,b=f*R**BigInt(2*j);s+=j%2?-floor(a,b):ceil(a,b)}return s}
let free=[0n],sum=0n;for(let p=1;p<=16;p++){sum+=cosU(p);free.push(floor(-4n*sum*T,R))}if(String(free)!==String(author.free.out))throw Error("free");for(let o of results){let L=free[o.p]-ceil(u*BigInt(o.p)+32n*c,T);if(String(L)!==author.rows[o.m].free)throw Error("free row");o.free=String(L);o.freeGap=String(L-U)}
let L=BigInt(results[0].L)+floor(16n*u+32n*c,T)-10n; // author used conservative 10 ticks, verify their fixed lower separately
let raw=BigInt(results[0].L)+floor(16n*u+32n*c,T);
let Lplus=BigInt(author.TplusFloor);if(Lplus>raw||raw-Lplus>20n)throw Error("charge floor");
let Dfree=floor((free[16]*T-32n*c-U*T)*T,u),Dlocal=floor((Lplus*T-32n*c-U*T)*T,2n*u);if(String(Dfree)!==author.Dfree||String(Dlocal)!==author.Dlocal)throw Error("D");
return {totalStates,totalEdges,coverage,bonds,mult,localSectors:all.reduce((s,m)=>s+m.size,0),rows:results,pi:[String(pl),String(ph)],free:free.map(String),TplusRaw:String(raw),TplusFloor:String(Lplus),Dfree:String(Dfree),Dlocal:String(Dlocal)}
}
if(typeof module!=="undefined")module.exports={checkHH};
