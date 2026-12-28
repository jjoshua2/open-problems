function peer(prior,author){
const abs=x=>x<0n?-x:x,g=(a,b)=>{a=abs(a);b=abs(b);while(b){let r=a%b;a=b;b=r}return a};
class R{constructor(a,b=1n){if(a instanceof R){this.n=a.n;this.d=a.d;return}if(typeof a==="string"&&a.includes("/"))[a,b]=a.split("/").map(BigInt);a=BigInt(a);b=BigInt(b);if(!b)throw Error("div0");if(b<0n){a=-a;b=-b}let k=g(a,b);this.n=a/k;this.d=b/k}plus(x){x=new R(x);return new R(this.n*x.d+this.d*x.n,this.d*x.d)}minus(x){x=new R(x);return this.plus(new R(-x.n,x.d))}times(x){x=new R(x);return new R(this.n*x.n,this.d*x.d)}over(x){x=new R(x);return new R(this.n*x.d,this.d*x.n)}power(n){return n<0?new R(this.d,this.n).power(-n):new R(this.n**BigInt(n),this.d**BigInt(n))}str(){return this.n+"/"+this.d}positive(){return this.n>0n}}
const r=(a,b=1n)=>new R(a,b),z=r(0),o=r(1),fac=n=>{let x=1n;for(let i=1;i<=n;i++)x*=BigInt(i);return x},choose=(n,k)=>fac(n)/fac(k)/fac(n-k),I=(n,a)=>r(fac(n)).over(a.power(n+1));
const orbit=[1,2,3].map(n=>{let scale=n===2?r(1,2):o,rate=r(2,n),p=Array.from({length:n},(_,j)=>scale.times(r((-1)**j)).times(r(choose(n,j+1),fac(j))).times(r(4,n).power(j)));return{rate,p,n}});
const dpoly=(p,a)=>Array.from({length:p.length},(_,j)=>(p[j+1]||z).times(j+1).minus(a.times(p[j])));
for(let {p,rate,n} of orbit){let d=dpoly(p,rate),dd=dpoly(d,rate),out=Array(p.length+2).fill(z);for(let j=0;j<p.length;j++){out[j+2]=out[j+2].plus(dd[j]).minus(p[j].times(r(4,n*n)));out[j+1]=out[j+1].plus(d[j].times(2)).plus(p[j].times(4))}if(out.some(x=>x.n))throw Error("ODE")}
function product(a,b){let p=Array(a.p.length+b.p.length-1).fill(z);for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++)p[i+j]=p[i+j].plus(a.p[i].times(b.p[j]));return {p,rate:a.rate.plus(b.rate)}}
const G=orbit.map(a=>orbit.map(b=>{let c=product(a,b);return c.p.reduce((s,x,j)=>s.plus(x.times(I(j+2,c.rate))),z)}));let S=[G[0][0].times(G[1][1]),G[0][0].times(G[2][2])];
function tri(p,t,a,b){let sum=z;for(let k=0;k<=t;k++)sum=sum.plus(b.power(k).over(fac(k)).times(I(p+k,a.plus(b))));return I(t,b).times(I(p,a).minus(sum))}
let terms=0;
function integral(a,b,m){let z1=z;for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++){let aa=a.p[i].times(b.p[j]);for(let [u,v,c] of (m===1?[[1,0,o],[-1,2,r(1,3)]]:[[2,0,o],[0,2,o]])){z1=z1.plus(aa.times(c).times(tri(i+2+u,j+2+v,a.rate,b.rate).plus(tri(j+2+u,i+2+v,b.rate,a.rate))));terms+=2}}return z1}
const f=[[[0,1,1],[1,0,-1]],[[0,2,1],[2,0,-1]]];
let J=[1,2].map(m=>f.map(a=>f.map(b=>{let sum=z;for(let [i,j,c]of a)for(let [k,l,d]of b)sum=sum.plus(integral(product(orbit[i],orbit[k]),product(orbit[j],orbit[l]),m).times(r(c*d,2)));return sum})));
let str=x=>x.str(),mat=a=>a.map(x=>x.map(str)),Gs=mat(G),Js=J.map(mat);
for(let m=0;m<2;m++){let old=prior.rows.find(x=>x.n===3&&x.l===0&&x.sg===-1&&x.m===m+1);if(JSON.stringify(old.J)!==JSON.stringify(Js[m])||JSON.stringify(old.ss)!==JSON.stringify(S.map(str)))throw Error("prior mismatch")}
if(JSON.stringify(Gs)!==JSON.stringify(author.Gram)||JSON.stringify(S.map(str))!==JSON.stringify(author.S)||JSON.stringify(Js)!==JSON.stringify(author.J))throw Error("author matrix");
let dets=J.map(a=>a[0][0].times(a[1][1]).minus(a[0][1].times(a[1][0])));if(dets.some(x=>!x.positive())||J.some(a=>!a[0][0].positive()))throw Error("PD");
let K=dets[0].over(J[0][0][0]),bare=r(-20,9),tail=r(-17,8),U=r(-2173857743160n,10n**12n),other=r(-2173072949337n,10n**12n);let rawAux=bare.plus(S[1].over(K)),rawNo=bare.plus(S[1].over(J[0][1][1]));
let gates=[r(-54,25),tail,U.plus(r(1,10000))].map(t=>{let d=t.minus(bare),a=S[1].minus(d.times(K)),b=S[1].minus(d.times(J[0][1][1])),c=S[1].minus(d.power(2).times(J[1][1][1]));return{t:t.str(),aux:a.str(),direct:b.str(),sq:c.str(),auxPass:a.positive(),directPass:b.positive(),sqPass:c.positive(),barePass:!d.positive()}});
let result={Gram:Gs,S:S.map(str),J:Js,K1:K.str(),rawAux:rawAux.str(),rawNo:rawNo.str(),gates,tail:tail.str(),bare:bare.str(),tripletU:U.str(),tripletRadialSep:tail.minus(U).str(),otherFloor:other.str(),globalNextSep:other.minus(U).str()};if(JSON.stringify(result)!==JSON.stringify(author))throw Error("endpoint mismatch");
return{...result,terms,dets:dets.map(str),verified:true}}
