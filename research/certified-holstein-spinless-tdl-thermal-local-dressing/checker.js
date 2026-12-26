function certify(inputs,squarePrior){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g} add(x){return new Q(this.a*x.b+x.a*this.b,this.b*x.b)} neg(){return new Q(-this.a,this.b)} sub(x){return this.add(x.neg())} mul(x){return new Q(this.a*x.a,this.b*x.b)} div(x){return new Q(this.a*x.b,this.b*x.a)} cmp(x){let d=this.a*x.b-x.a*this.b;return d<0n?-1:d>0n?1:0} str(){return this.a+"/"+this.b} decimal(up=true,d=12){let scale=10n**BigInt(d),a=this.a*scale,b=this.b,z=a/b;if(up&&a%b>0n)z++;if(!up&&a%b<0n)z--;let s=(z<0n?-z:z).toString().padStart(d+1,"0");return (z<0n?"-":"")+s.slice(0,-d)+"."+s.slice(-d)}}
function q(x){x=String(x);let s=x.startsWith("-")?-1n:1n;if(s<0n)x=x.slice(1);let [a,b=""]=x.split(".");return new Q(s*BigInt(a+b),10n**BigInt(b.length))}
const z=q(0),one=q(1),two=q(2),four=q(4),v=q(".25"),kU=q(".637"),piL=q("3.14159"),piU=q("3.14160"),max=(a,b)=>a.cmp(b)>=0?a:b,min=(a,b)=>a.cmp(b)<=0?a:b,pos=a=>max(a,z),R=s=>new Q(...s.split("/")),sq=x=>x.mul(x);
function expNeg(x){if(x.cmp(z)<0)throw Error("exp arg");let j=0,y=x;while(y.cmp(one)>0){y=y.div(two);j++}let t=one,s=one,l,u;for(let n=1;n<=36;n++){t=t.mul(y).div(q(n)).neg();s=s.add(t);if(n===35)l=s;if(n===36)u=s}let S=10n**100n,lo=l.a*S/l.b,hi=(u.a*S+u.b-1n)/u.b;if(lo<0n||hi>S)throw Error("exp initial");for(let n=0;n<j;n++){lo=lo*lo/S;hi=(hi*hi+S-1n)/S}return[new Q(lo,S),new Q(hi,S)]}
let at=(x,n)=>{let s=z,t=x;for(let i=0;i<=n;i++){s=s.add(t.div(q(2*i+1)));t=t.mul(x).mul(x).neg()}return s};let lo=four.mul(at(one.div(two),15).add(at(one.div(q(3)),15))),hi=four.mul(at(one.div(two),16).add(at(one.div(q(3)),16)));if(lo.cmp(piL)<=0||hi.cmp(piU)>=0||two.div(piL).cmp(kU)>=0)throw Error("pi/k");
let s=one,t=one;for(let i=1;i<=30;i++){t=t.mul(q(".694")).div(q(i));s=s.add(t)}if(s.cmp(two)<=0)throw Error("log2");
function band(g,k,T){if(k.cmp(z)<=0)return z;let s=z;for(let [a,b] of [[q(".5"),q(2)],[q(2),q(4)],[q(4),q(8)],[q(8),q(16)]]){let f=x=>sq(x).div(sq(one.add(sq(x)))),wt=min(f(a),f(b)),cnt=pos(b.sub(a).div(two.mul(piU)).sub(T)),term=q(16).mul(sq(g)).mul(k).mul(wt).mul(cnt).div(sq(two.div(k).add(b)));s=s.add(term)}return s}
function calc(g,U,T){
let [rL,rU]=expNeg(one.div(T)),nbU=rU.div(one.sub(rU)),nbL=rL.div(one.sub(rL)),cothU=one.add(two.mul(nbU));
let k0=pos(sq(g).div(two).neg().sub(U).sub(T.mul(q(".694").add(nbU))));
let tauL=expNeg(sq(g).mul(cothU))[0],tau2=sq(tauL),kD=T.mul(tau2).div(two.mul(four.mul(sq(T)).add(tau2))),k=max(k0,kD);
if(k.cmp(kU)>0)throw Error("K range");
let m=kU.div(v),h=one.div(two.mul(T)),p1=one.sub(expNeg(m.add(one).mul(h))[1]).div(m.add(one)),p2=one.sub(expNeg(m.sub(one).mul(h))[1]).div(m.sub(one));
let C=two.mul(g).mul(v).mul(p1.add(rL.mul(p2))).div(one.sub(rL)),chi=two.mul(v).div(m).mul(one.sub(expNeg(m.mul(h))[1]));
let Xzero=four.mul(sq(g)).mul(T).mul(chi),Xc=sq(C).div(v),X=max(Xzero,Xc),Abel=sq(g).mul(chi).div(T).mul(rL).div(sq(one.sub(rL))),direct=pos(sq(C).div(four.mul(v)).sub(nbU)),P=max(Abel,direct);
let nuL=two.mul(piL).mul(T),nuU=two.mul(piU).mul(T),Yfirst=k.cmp(z)>0?q(16).mul(sq(g)).mul(T).mul(sq(nuL)).mul(k).div(sq(one.add(sq(nuU))).mul(sq(two.div(k).add(nuU)))):z,Yband=band(g,k,T),Y=max(Yfirst,Yband),Yupper=cothU.sub(Y);
return{T:T.str(),k0,kD,k,tauL,C,chi,Xzero,Xc,X,Abel,direct,P,Yfirst,Yband,Y,Yupper,nbL,nbU,coldR:band(g,k0,T),coldFree:two.mul(nbU)};}
function fmt(o){let r={};for(let [k,v] of Object.entries(o))r[k]=v instanceof Q?{exact:v.str(),lower:v.decimal(false),upper:v.decimal(true)}:v;return r}
let rows=[];for(let inp of inputs){let g=q(inp.g),U=q(inp.U),doit=T=>calc(g,U,T),strict=T=>{let x=doit(T);return x.coldR.cmp(x.coldFree)>0};
let l=50,u=200;while(l+1<u){let m=(l+u)>>1;if(strict(new Q(BigInt(m),1000n)))l=m;else u=m}let a=doit(new Q(BigInt(l),1000n)),b=doit(new Q(BigInt(u),1000n));if(a.coldR.cmp(a.coldFree)<=0||b.coldR.cmp(b.coldFree)>0)throw Error("cold boundary");
let named=[".025",".05",".1",".125",".15",".25",".5","1","2","4","8"].map(q).map(doit);if(named.some(x=>x.C.cmp(z)<=0||x.P.cmp(z)<=0||x.X.cmp(z)<=0||x.Y.cmp(z)<=0))throw Error("named sign");rows.push({id:inp.id,g:inp.g,U:inp.U,through:a.T,next:b.T,end:fmt(a),nonwin:fmt(b),named:named.map(fmt)})}
let squareControls=squarePrior.filter(x=>x.id.includes("square")).map(r=>{let c=R(r.C_upper).neg(),vU=R(r.variance_upper),X=sq(c).div(vU),P=pos(sq(c).div(four.mul(vU)).sub(R(r.nB_upper)));if(X.cmp(R(r.X_variance_enhancement_lower))>0||P.cmp(R(r.excess_lower))>0)throw Error("square control changed");return{id:r.id,T:r.T,newX:X.str(),oldX:r.X_variance_enhancement_lower,newP:P.str(),oldP:r.excess_lower}});
return{rows,squareControls};}