function certify(plan){
const gcd=(a,b)=>{while(b){let c=a%b;a=b;b=c}return a<0n?-a:a};
class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g} add(x){return new Q(this.a*x.b+x.a*this.b,this.b*x.b)} neg(){return new Q(-this.a,this.b)} sub(x){return this.add(x.neg())} mul(x){return new Q(this.a*x.a,this.b*x.b)} div(x){return new Q(this.a*x.b,this.b*x.a)} cmp(x){let d=this.a*x.b-x.a*this.b;return d<0n?-1:d>0n?1:0} str(){return this.a+"/"+this.b} decimal(up=true,d=12){let scale=10n**BigInt(d),a=this.a*scale,b=this.b,z=a/b;if(up&&a%b>0n)z++;if(!up&&a%b<0n)z--;let s=(z<0n?-z:z).toString().padStart(d+1,"0");return (z<0n?"-":"")+s.slice(0,-d)+"."+s.slice(-d)}}
function q(x){x=String(x);let s=x.startsWith("-")?-1n:1n;if(s<0n)x=x.slice(1);let [a,b=""]=x.split(".");return new Q(s*BigInt(a+b),10n**BigInt(b.length))}
const z=q(0),one=q(1),two=q(2),four=q(4),piL=q("3.14159"),piU=q("3.14160"),R=s=>String(s).includes("/")?new Q(...String(s).split("/")):q(String(s)),max=(a,b)=>a.cmp(b)>=0?a:b,pos=x=>max(z,x),F=x=>({exact:x.str(),lower:x.decimal(false),upper:x.decimal(true)});
function at(x,n){let s=z,t=x;for(let i=0;i<=n;i++){s=s.add(t.div(q(2*i+1)));t=t.mul(x).mul(x).neg()}return s}
if(four.mul(at(one.div(two),15).add(at(one.div(q(3)),15))).cmp(piL)<=0||four.mul(at(one.div(two),16).add(at(one.div(q(3)),16))).cmp(piU)>=0)throw Error("pi");
const ceil100=x=>new Q((x.a*100n+x.b-1n)/x.b,100n);
function error(w){return piU.mul(piU).div(q(8).mul(w).mul(w))}

const y=R("177/200"),root=q("2.449");
if(root.mul(root).cmp(q(6))>=0)throw Error("sqrt6");
let far=q(3).mul(one.sub(y)).add(R("3/2")).sub(q(3).div(one.add(y))),near=R("3/2").mul(root).mul(y).sub(q(3));
if(far.cmp(R("1/4"))<=0||near.cmp(R("1/4"))<=0)throw Error("angular reserve");
let rows=[];for(let inp of plan.inputs){let r=R(inp.R),L=R(inp.L),U=R(inp.U);
for(let f of plan.outerFractions){let r1=r.mul(R(f));let results=[];for(let m of plan.methods){let A=R(m.atomic).add(q(3).div(r)),b=R(m.b),r0=ceil100(b.div(A.sub(L))),l1=A.sub(b.div(r1));if(A.sub(L).sub(b.div(r0)).cmp(z)<0)throw Error("support");
if(r1.cmp(r0)<=0){results.push({label:m.label,r0:r0.str(),outer:F(l1),P:F(z),status:"no profile"});continue}
let I=error(r1.sub(r0)),den=l1.sub(L);if(den.cmp(z)<=0)throw Error("den");let raw=l1.sub(U).div(den.add(I)),P=pos(raw);if(P.cmp(one)>0)throw Error("prob");results.push({label:m.label,r0:r0.str(),outer:F(l1),I:F(I),P:F(P),raw:F(raw)})}
let p0=R(results[0].P.exact),pt=R(results[2].P.exact),pa=R(results[3].P.exact);rows.push({id:inp.id,f,r1:F(r1),results,triangleWins:pt.cmp(p0)>0,angularWins:pa.cmp(p0)>0,angularIncrement:pa.cmp(pt)>0,rescue:p0.cmp(z)===0&&pa.cmp(z)>0})}}
return {far:F(far),near:F(near),rows};}