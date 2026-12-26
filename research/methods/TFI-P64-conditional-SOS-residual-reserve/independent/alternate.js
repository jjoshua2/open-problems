function alt(){
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a};class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g}add(x){return new Q(this.a*x.b+x.a*this.b,this.b*x.b)}sub(x){return new Q(this.a*x.b-x.a*this.b,this.b*x.b)}mul(x){return new Q(this.a*x.a,this.b*x.b)}div(x){return new Q(this.a*x.b,this.b*x.a)}le(x){return this.a*x.b<=x.a*this.b}str(){return this.a+"/"+this.b}}
let q=(a,b)=>new Q(a,b),P=q(1).sub(q(-72933436602n,24000000000n).sub(q(-3233395101296n,1000000000000n)).mul(q(4))).div(q(2));
let pLo=q(33193,200000),pHi=q(8299,50000),r=q(669,1000),t=q(409,500),a=q(4149,50000),s=q(4073,10000),S=q(163,400),R=q(12387,20000000),A=q(1109,200000),r0=q(-64912952087n,20000000000n),err=q(1,10000000);
if(!P.le(r.mul(pLo))||!P.le(t.mul(t).mul(pLo))||!a.mul(q(2)).le(pLo)||!s.mul(s).le(pLo)||!pHi.le(S.mul(S))||!pHi.le(q(1,4)))throw Error("ratio");
let C=R.sub(a.mul(A)).div(s.sub(a)),simple=t.mul(R),mixed=r.mul(R).add(t.sub(r).mul(S).mul(C)),F=r0.sub(err).sub(mixed),target=q(-32460920,10000000),old=q(-32462676,10000000),gain=target.sub(old);
if(!q(0).le(C)||!mixed.le(simple)||!target.le(F)||!old.le(target)||!gain.le(q(1,2000)))throw Error("bound");
let raw={pLo,pHi,pNew:P,rr:r,t,a,s,S,R,A,r0,err,C,simple,mixed,F,target,gain};
return {...Object.fromEntries(Object.entries(raw).map(([k,v])=>[k,v.str()])),P256Conditional:target.str(),noActiveChange:true}
}