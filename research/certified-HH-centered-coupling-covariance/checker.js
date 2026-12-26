function certify(inputs){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g} add(x){return new Q(this.a*x.b+x.a*this.b,this.b*x.b)} neg(){return new Q(-this.a,this.b)} sub(x){return this.add(x.neg())} mul(x){return new Q(this.a*x.a,this.b*x.b)} div(x){return new Q(this.a*x.b,this.b*x.a)} cmp(x){let d=this.a*x.b-x.a*this.b;return d<0n?-1:d>0n?1:0} str(){return this.a+"/"+this.b} decimal(up=true,d=12){let scale=10n**BigInt(d),a=this.a*scale,b=this.b,z=a/b;if(up&&a%b>0n)z++;if(!up&&a%b<0n)z--;let s=(z<0n?-z:z).toString().padStart(d+1,"0");return (z<0n?"-":"")+s.slice(0,-d)+"."+s.slice(-d)}}
function q(x){x=String(x);let s=x.startsWith("-")?-1n:1n;if(s<0n)x=x.slice(1);let [a,b=""]=x.split(".");return new Q(s*BigInt(a+b),10n**BigInt(b.length))}
let zero=q(0),one=q(1),five=q(5),four=q(4),two=q(2),k=q("-1.415");
function eLower(x){let s=one,t=one;for(let i=1;i<=30;i++){t=t.mul(x).div(q(i));s=s.add(t)}return s}
if(eLower(q("1.387")).cmp(four)<=0||k.mul(k).cmp(two)<=0||k.cmp(zero)>=0)throw Error("constant");
let refs=[["1",".459"],["2",".146"],["3",".052"]].map(([x,y])=>{let A=eLower(q(x)),B=eLower(q(y));if(A.sub(one).mul(B).cmp(A)<=0)throw Error("log bound");return {x:q(x),S:q("1.387").add(q(y))}});
let rows=[];for(let r of inputs){let U=q(r.U),prior=q(r.prior),ds=r.donors.map(d=>{let gd=q(d.g),L=q(d.L),a=gd.mul(gd).div(five),base=q(".5").sub(two.mul(a)),gap=four.sub(gd),m=U.sub(L).add(four.mul(four).sub(gd.mul(gd)).div(five)),old=U.sub(L).div(gap).add(q("1.6")),dH=L.sub(k).sub(base);if(dH.cmp(zero)<0)throw Error("unexpected reference slack");let lines=refs.map(({x,S})=>({x:x.str(),s:S.add(x.mul(dH).div(five)),xq:x}));return {d,gap,m,old,lines};});
function best(T){let z=[];for(let d of ds)for(let l of d.lines){if(l.xq.mul(T).cmp(five)>0)continue;let C=d.m.add(T.mul(l.s)).div(d.gap);z.push({donor:d.d.g,x:l.x,value:C});}z.sort((a,b)=>a.value.cmp(b.value));return z;}
let controls=ds.map(d=>({donor:d.d.g,centered:d.m.div(d.gap).str(),centeredUpper:d.m.div(d.gap).decimal(),unshiftedUpper:d.old.decimal(),beatsPrior:d.m.div(d.gap).cmp(prior)<0,unshiftedBeatsPrior:d.old.cmp(prior)<0,lines:d.lines.map(l=>({x:l.x,Supper:l.s.str(),zeroT:d.m.neg().div(l.s).str()}))}));
let root=zero;for(let d of ds)for(let l of d.lines){let a=d.m.neg().div(l.s),limit=five.div(l.xq);if(a.cmp(limit)>0)a=limit;if(a.cmp(root)>0)root=a;}let n=root.a*1000n/root.b,endpoint=new Q(n,1000n),next=new Q(n+1n,1000n);
if(best(endpoint)[0].value.cmp(zero)>=0||best(next)[0].value.cmp(zero)<0)throw Error("endpoint");
let temps=["0",".05",".1",".2",".3",".35",".4",".5",".6",".7",".75",".8",".85",".9"].map(q).concat([endpoint,next]);let outcomes=temps.map(T=>{let z=best(T),b=z[0];return {T:T.str(),selected:b.donor,x:b.x,Cexact:b.value.str(),Cupper:b.value.decimal(),negative:b.value.cmp(zero)<0,all:z.map(v=>({donor:v.donor,x:v.x,Cupper:v.value.decimal()}))}});
rows.push({id:r.id,prior:r.prior,controls,zeroBoundary:root.str(),zeroBoundaryLower:root.decimal(false),temperatureThrough:endpoint.decimal(false,3),next:next.decimal(false,3),outcomes});
}return rows;
}