function controls(){
const gcd=(a,b)=>{while(b){let c=a%b;a=b;b=c}return a<0n?-a:a};
class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g} add(x){return new Q(this.a*x.b+x.a*this.b,this.b*x.b)} neg(){return new Q(-this.a,this.b)} sub(x){return this.add(x.neg())} mul(x){return new Q(this.a*x.a,this.b*x.b)} div(x){return new Q(this.a*x.b,this.b*x.a)} cmp(x){let d=this.a*x.b-x.a*this.b;return d<0n?-1:d>0n?1:0} str(){return this.a+"/"+this.b} decimal(up=true,d=12){let scale=10n**BigInt(d),a=this.a*scale,b=this.b,z=a/b;if(up&&a%b>0n)z++;if(!up&&a%b<0n)z--;let s=(z<0n?-z:z).toString().padStart(d+1,"0");return (z<0n?"-":"")+s.slice(0,-d)+"."+s.slice(-d)}}
function q(x){x=String(x);let s=x.startsWith("-")?-1n:1n;if(s<0n)x=x.slice(1);let [a,b=""]=x.split(".");return new Q(s*BigInt(a+b),10n**BigInt(b.length))}
let zero=q(0),one=q(1),count=0,strict=0,equal=0,degenerate=0;
for(let n=1;n<=6;n++)for(let seed=0;seed<4;seed++){
let p=Array.from({length:n},(_,i)=>new Q(BigInt((i+seed)%5),4n));
for(let k=0;k<=n;k++){
let P=zero,P1=p.map(()=>zero),P0=p.map(()=>zero);
for(let m=0;m<(1<<n);m++){let bits=Array.from({length:n},(_,i)=>(m>>i)&1);if(bits.reduce((a,b)=>a+b,0)>k)continue;
let w=bits.reduce((a,b,i)=>a.mul(b?p[i]:one.sub(p[i])),one);P=P.add(w);
for(let i=0;i<n;i++){let W=bits.reduce((a,b,j)=>i===j?a:a.mul(b?p[j]:one.sub(p[j])),one);if(bits[i])P1[i]=P1[i].add(W);else P0[i]=P0[i].add(W);}
}
let V=P.mul(one.sub(P)),sum=zero;for(let i=0;i<n;i++){let d=P1[i].sub(P0[i]);sum=sum.add(p[i].mul(one.sub(p[i])).mul(d).mul(d))}
if(sum.cmp(V)>0)throw Error("ANOVA");count++;if(V.cmp(zero)===0)degenerate++;else if(sum.cmp(V)<0)strict++;else equal++;
}}
return{count,strict,equal,degenerate};}