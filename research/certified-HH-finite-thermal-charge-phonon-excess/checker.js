function certify(inputs,covRows){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g} add(x){return new Q(this.a*x.b+x.a*this.b,this.b*x.b)} neg(){return new Q(-this.a,this.b)} sub(x){return this.add(x.neg())} mul(x){return new Q(this.a*x.a,this.b*x.b)} div(x){return new Q(this.a*x.b,this.b*x.a)} cmp(x){let d=this.a*x.b-x.a*this.b;return d<0n?-1:d>0n?1:0} str(){return this.a+"/"+this.b} decimal(up=true,d=12){let scale=10n**BigInt(d),a=this.a*scale,b=this.b,z=a/b;if(up&&a%b>0n)z++;if(!up&&a%b<0n)z--;let s=(z<0n?-z:z).toString().padStart(d+1,"0");return (z<0n?"-":"")+s.slice(0,-d)+"."+s.slice(-d)}}
function q(x){x=String(x);let s=x.startsWith("-")?-1n:1n;if(s<0n)x=x.slice(1);let [a,b=""]=x.split(".");return new Q(s*BigInt(a+b),10n**BigInt(b.length))}
const zero=q(0),one=q(1),two=q(2),four=q(4),five=q(5),g=four,omega=five,a=q("3.2");
const max=(a,b)=>a.cmp(b)>=0?a:b,min=(a,b)=>a.cmp(b)<=0?a:b,positive=x=>max(zero,x),R=s=>{let [a,b]=s.split("/");return new Q(a,b)};
function expNeg(x){if(x.cmp(zero)<0)throw Error("exp arg");let j=0,y=x;while(y.cmp(one)>0){y=y.div(two);j++}let t=one,s=one,l,u;for(let n=1;n<=36;n++){t=t.mul(y).div(q(n)).neg();s=s.add(t);if(n===35)l=s;if(n===36)u=s}let S=10n**60n,lo=l.a*S/l.b,hi=(u.a*S+u.b-1n)/u.b;if(lo<0n||hi>S)throw Error("exp initial");for(let n=0;n<j;n++){lo=lo*lo/S;hi=(hi*hi+S-1n)/S}return[new Q(lo,S),new Q(hi,S)]}
let el=one,et=one;for(let n=1;n<=30;n++){et=et.mul(q("1.387")).div(q(n));el=el.add(et)}if(el.cmp(four)<=0)throw Error("constant");
function kinetic(r){let N=q(r.id.startsWith("504")?504:32),O=r.id.endsWith("O"),pL=q("3.14159"),pU=q("3.14160");let at=(x,n)=>{let z=zero,t=x;for(let i=0;i<=n;i++){z=z.add(t.div(q(2*i+1)));t=t.mul(x).mul(x).neg()}return z};let lo=four.mul(at(one.div(two),15).add(at(one.div(q(3)),15))),hi=four.mul(at(one.div(two),16).add(at(one.div(q(3)),16)));if(lo.cmp(pL)<=0||hi.cmp(pU)>=0)throw Error("pi");let d=O?two.mul(N.add(one)):N,x=pL.div(d),y=pU.div(d),s=x.sub(y.mul(y).mul(y).div(q(6)));let K=O?two.div(N).mul(one.div(s).sub(one)):four.div(N.mul(s));let k=q(O?"1.252":r.id.startsWith("504")?"1.274":"1.276");if(k.cmp(K)<0)throw Error("kinetic");return k}function calc(r,cov,T){let k=kinetic(r);
let U=q(r.U),[bL,bU]=expNeg(omega.div(T)),nbL=bL.div(one.sub(bL)),nbU=bU.div(one.sub(bU)),entropy=q("1.387").add(nbU);
let Dlines=r.electronic.map(d=>{let c=q(d.g).mul(q(d.g)).div(omega),dU=two.mul(a.sub(c));return q(d.L).add(c).sub(a).sub(U).sub(T.mul(entropy)).div(dU)});
let Ddonor=positive(Dlines.reduce(max)),Dsimple=positive(k.neg().sub(a).sub(U).sub(T.mul(entropy)).div(q("5.4"))),Dpressure=max(Ddonor,Dsimple);
let Csec=zero;for(let d of cov.controls){let gap=g.sub(q(d.donor));for(let l of d.lines){if(R(l.x).mul(T).cmp(omega)>0)continue;let c=R(d.centered).add(T.mul(R(l.Supper)).div(gap)).neg();Csec=max(Csec,c)}}
let Dcov=omega.mul(Csec).div(four.mul(g)),D=max(Dpressure,Dcov),v=two.mul(D);
if(D.cmp(q(".5"))>0)throw Error("bad D");
let cothU=one.add(two.mul(nbU)),chiC=Csec.div(g.mul(cothU));
let chiJ=zero;if(v.cmp(zero)>0){let x=k.div(two.mul(T).mul(v)),p=one.add(x).add(x.mul(x).div(two)).add(x.mul(x).mul(x).div(q(6)));chiJ=two.mul(v).mul(v).div(k).mul(one.sub(one.div(p)))}
let chi=max(chiC,chiJ),c=max(Csec,two.mul(g).mul(T).mul(chi).div(omega));
let Xold=four.mul(g).mul(g).mul(T).mul(chi).div(omega.mul(omega)),Xnew=c.mul(c),X=max(Xold,Xnew);
let Abel=g.mul(g).mul(chi).div(T).mul(bL).div(one.sub(bL).mul(one.sub(bL)));
let direct=positive(c.mul(c).div(four).sub(nbU)),P=max(Abel,direct);
let oldAbelC=g.mul(g).mul(chiC).div(T).mul(bL).div(one.sub(bL).mul(one.sub(bL)));
return {T:T.str(),Dpressure,Ddonor,Dsimple,Dcov,D,v,chiJ,chiC,chi,c,Csec,Xold,Xnew,X,Abel,direct,P,oldAbelC,nbL,nbU,Dlines};}
function format(o){let r={};for(let [k,v] of Object.entries(o))r[k]=v instanceof Q?{exact:v.str(),lower:v.decimal(false)}:Array.isArray(v)?v.map(x=>x.str()):v;return r}
let result=[];for(let [i,r] of inputs.entries()){let cov=covRows[i];if(r.id!==cov.id)throw Error("order");
let test=T=>calc(r,cov,T);let stop=(threshold)=>{let lo=0,hi=1500;while(lo+1<hi){let x=(lo+hi)>>1;if(test(new Q(BigInt(x),1000n)).Dpressure.cmp(threshold)>0)lo=x;else hi=x}let a=test(new Q(BigInt(lo),1000n)),b=test(new Q(BigInt(hi),1000n));if(a.Dpressure.cmp(threshold)<=0||b.Dpressure.cmp(threshold)>0)throw Error("boundary");return{through:a.T,next:b.T,end:format(a),nonwin:format(b)}};
let e=stop(q(".25")),v=stop(zero);
let named=[".05",".1",".15",".2",".25",".3",".4",".5",".6",".7",".75",".8",".85",".9",".95","1","1.1","1.25"].map(q).map(test).map(format);
let gFloor=r.electronic.map(d=>{let c=q(d.g).mul(q(d.g)).div(omega);return q(d.L).add(c).sub(a).sub(q(r.U)).div(two.mul(a.sub(c)))}).reduce(max);
result.push({id:r.id,kUpper:kinetic(r).str(),groundPressureControl:gFloor.str(),priorGroundD:r.priorD,priorGroundBare:r.priorBare,enhancedDoublon:e,positiveD:v,named});
}return result;}