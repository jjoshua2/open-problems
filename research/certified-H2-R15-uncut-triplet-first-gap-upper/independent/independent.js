function integrator(){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a),R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero d");let g=gcd(a,b);if(b<0n)g=-g;return [a/g,b/g]},z=R(0),one=R(1),plus=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),sc=(a,n,d=1n)=>mul(a,R(n,d)),fmt=a=>a.join("/"),parse=s=>R(...s.split("/")),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];let fac=[1n];for(let i=1;i<=200;i++)fac.push(fac.at(-1)*BigInt(i));const F=n=>fac[n],C=(n,k)=>F(n)/(F(k)*F(n-k)),pow=(a,n)=>n>=0?R(a[0]**BigInt(n),a[1]**BigInt(n)):R(a[1]**BigInt(-n),a[0]**BigInt(-n));
const key=a=>a.join(","),unkey=s=>s.split(",").map(Number),sum=(a,b)=>a.map((x,i)=>x+b[i]);
function acc(m,k,v){if(v[0]===0n)return;let a=plus(m.get(k)||z,v);if(a[0])m.set(k,a);else m.delete(k)}
let M0=new Map(),K0=new Map(),charge0=new Map(),kernel0=new Map(),W0=new Map();
function moment(a){let k=key(a);if(M0.has(k))return M0.get(k);let [x,y,z0,r]=a;if((x|y|z0)&1)return z;let half=(x+y+z0)/2,angular=R(F(x)*F(y)*F(z0)*F(half),F(x/2)*F(y/2)*F(z0/2)*F(2*half+1)),n=x+y+z0+r;if(n+2<0)throw Error("radial");let out=mul(angular,R(F(n+2),2n**BigInt(n+1)));M0.set(k,out);return out;}
function gradPair(a,b){let k=key([...a,...b]);if(K0.has(k))return K0.get(k);let s=sum(a,b),v=z;for(let i=0;i<3;i++)if(a[i]&&b[i]){let t=[...s];t[i]-=2;v=plus(v,sc(moment(t),a[i]*b[i]))}let c=a[3]*(b[0]+b[1]+b[2])+b[3]*(a[0]+a[1]+a[2])+a[3]*b[3];if(c){let t=[...s];t[3]-=2;v=plus(v,sc(moment(t),c))}K0.set(k,v);return v;}
// Direct multivariate multinomial expansion of (1+t/2) K² (1+K[t+t²/4-w·u/2-u²/4])^-2,
// avoid author derivative recurrence.
function charge(a){let id=key(a);if(charge0.has(id))return charge0.get(id);let [x,y,z0,r]=a,p=new Map;for(let qx=0;qx<=x/2;qx++)for(let qy=0;qy<=y/2;qy++)for(let qz=0;qz<=z0/2;qz++){let lx=x-2*qx,ly=y-2*qy,lz=z0-2*qz,lc=lx+ly+lz,qc=qx+qy+qz;for(let num=0;num<=1&&num<=r;num++)for(let tq=0;tq<=(r-num)/2;tq++){let tl=r-num-2*tq,n=lc+qc+tl+tq;let sign=(n+r+lc+qc)%2?-1n:1n;
let a0=F(x)*F(y)*F(z0)*F(r)*F(n)*BigInt(n+1)*sign,b0=F(lx)*F(ly)*F(lz)*F(qx)*F(qy)*F(qz)*F(tl)*F(tq)*2n**BigInt(lc+2*qc+2*tq+num);
acc(p,key([lx,ly,lz,n+2]),neg(R(a0,b0)));
}}acc(p,key([0,0,0,0]),moment(a));let atzero=z;for(let[k,v]of p)if(unkey(k).slice(0,3).every(x=>x===0))atzero=plus(atzero,v);if(atzero[0]!==0n)throw Error("charge neutrality "+id);charge0.set(id,p);return p;}
function deriv(p,rate,radial){let q=new Map;for(let [k,v]of p){let n=Number(k);acc(q,String(n-(radial?2:1)),sc(v,n));if(rate)acc(q,String(n-(radial?1:0)),sc(v,-rate))}return q}
function kernel(x,y,zz,n){
let k=key([x,y,zz,n]);if(kernel0.has(k))return kernel0.get(k);if(x%2||y%2)return [z,z];let a=x/2,b=y/2,m=a+b,factor=R(F(x)*F(y),F(a)*F(b)*2n**BigInt(m));
let bare=new Map([["-1",one]]),exp=new Map;
// Explicit residue sum for 4^n/(k²(k²+4)^n), no recurrence.
for(let i=0;i<n;i++)for(let j=0;j<n-i;j++){let c=n-1-i-j;acc(exp,String(i-1),R(-C(n+c-1,c),F(i)*2n**BigInt(j)*4n**BigInt(c)))}
for(let i=0;i<m;i++){bare=deriv(bare,0,true);exp=deriv(exp,2,true)}
for(let i=0;i<zz;i++){bare=deriv(bare,0,false);exp=deriv(exp,2,false)}
const ev=p=>{let t=z;for(let [k,v]of p)t=plus(t,mul(v,pow(R(15),Number(k))));return mul(t,factor)};
let out=[ev(bare),ev(exp)];kernel0.set(k,out);return out;}
function W(a,b){let id=key([...a,...b]);if(W0.has(id))return W0.get(id);let combined=new Map;for(let [k,v]of charge(a))for(let [l,w]of charge(b)){let x=unkey(k),y=unkey(l),s=sum(x,y);if(s[0]%2||s[1]%2)continue;acc(combined,key(s),(x[0]+x[1]+x[2])%2?neg(mul(v,w)):mul(v,w))};let o=[z,z];for(let[k,v]of combined){let s=kernel(...unkey(k));o[0]=plus(o[0],mul(v,s[0]));o[1]=plus(o[1],mul(v,s[1]))}W0.set(id,o);return o;}
function matrix(a,b){let norm=z,bare=z,exp=z; // group potential product coefficients, directly compute gradient cross terms
let pp=new Map;for(let [k,c]of a)for(let[l,e]of b){let x=unkey(k),y=unkey(l),s=sum(x,y),v=mul(c,e),a0=x.slice(0,4),a1=x.slice(4),b0=y.slice(0,4),b1=y.slice(4),m0=moment(s.slice(0,4)),m1=moment(s.slice(4));acc(pp,key(s),v);bare=plus(bare,sc(mul(v,plus(mul(gradPair(a0,b0),m1),mul(m0,gradPair(a1,b1)))),1,2));}
for(let [k,v]of pp){let s=unkey(k),a=s.slice(0,4),b=s.slice(4),w=W(a,b);norm=plus(norm,mul(v,mul(moment(a),moment(b))));bare=plus(bare,mul(v,w[0]));exp=plus(exp,mul(v,w[1]));}return {norm,bare,exp};}
const poly=a=>new Map(a.map(([k,v])=>[k,parse(v)]));
function combine(arr,coef){let p=new Map;for(let i=0;i<arr.length;i++)for(let [k,v]of arr[i])acc(p,k,mul(v,coef[i]));return p}
let eSum=one,term=one;for(let i=1;i<=160;i++){term=sc(term,30,i);eSum=plus(eSum,term)} // e^30 positive; next-to-last ratio <1/4 yields remainder < term
const elo=div(one,plus(eSum,term)),ehi=div(one,eSum),ceil=(x,D)=>{let n=x[0]*D,d=x[1];return n>=0n?(n+d-1n)/d:n/d};
function end(m){let shifted=div(plus(m.bare,mul(m.exp,m.exp[0]<0n?elo:ehi)),m.norm),total=sub(shifted,one);return {shifted:fmt(shifted),total:fmt(total),upperFHa:String(ceil(total,10n**15n))}}
return {R,plus,sub,mul,div,sc,fmt,parse,cmp,poly,combine,matrix,end,moment,charge,kernel,gradPair};
}
function prolatePeer(A,x,side,inv=0){let [i,j,k,r]=x;if(i%2||j%2)return A.zero;if(r<0||k<0||i<0||j<0)throw Error('power');const n=(i+j)/2,F=A.F,f=A.f,B=(n,k)=>F(n)/(F(k)*F(n-k)),p=(x,n)=>BigInt(x)**BigInt(n),df=n=>{let a=1n;for(let j=n;j>0;j-=2)a*=BigInt(j);return a};
let terms=new Map();function ins(a,b,v){let key=a+','+b;terms.set(key,A.add(terms.get(key)||A.zero,v))}
for(let u=0;u<=n;u++)for(let v=0;v<=n;v++)for(let z=0;z<=k;z++)for(let q=0;q<=r;q++){
// rho^n=(a²-R²)^n (R²-b²)^n/(4R²)^n; z^k=(side R²+a b)^k/(2R)^k; r^r=(a+side b)^r/2^r.
let num=B(n,u)*p(-225,n-u)*B(n,v)*p(225,n-v)*p(-1,v)*B(k,z)*p(side*225,k-z)*B(r,q)*p(side,q);let den=p(900,n)*p(30,k)*p(2,r),aa=2*u+z+r-q,bb=2*v+z+q,cf=A.mul(f(num,den),f(df(i-1)*df(j-1),df(i+j)));
if(inv){ins(aa+1,bb,A.mul(cf,f(1,30)));ins(aa,bb+1,A.mul(cf,f(-inv,30)))}else{ins(aa+2,bb,A.mul(cf,f(1,60)));ins(aa,bb+2,A.mul(cf,f(-1,60)))}
}
let sum=A.zero;for(let [s,c]of terms){let [a,b]=s.split(',').map(Number);if(b&1||!c[0])continue;let I=0n;for(let j=0;j<=a;j++)I+=F(a)/F(a-j)*15n**BigInt(a-j);sum=A.add(sum,A.mul(c,f(I*2n*p(15,b+1),b+1)))}return sum}
function prodMomentPeer(A,P,site=-1,inv=0){let mem=[new Map(),new Map()],M=(x,i)=>{let k=x.join(',');if(!mem[i].has(k))mem[i].set(k,prolatePeer(A,x,i===0?1:-1,i===site?inv:0));return mem[i].get(k)};let s=A.zero;for(let[k,c]of P){let x=A.D(k);s=A.add(s,A.mul(c,A.mul(M(x.slice(0,4),0),M(x.slice(4),1))))}return s}

function audit(row,prior,receipt){
let I=integrator(),P=I.poly(row.witness),q=I.poly(prior.witness),A={zero:I.R(0),one:I.R(1),f:I.R,F:n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n),mul:I.mul,add:I.plus,D:k=>k.split(",").map(Number),K:x=>x.join(",")};
if(P.size!==479||q.size!==P.size||[...P].some(([k,v])=>!q.has(k)||I.cmp(v,q.get(k))))throw Error("witness");
let parity=0;for(let [k,v]of P){let x=A.D(k),y=A.K([...x.slice(4),...x.slice(0,4)]),s=x.filter((_,i)=>i%4!==3).reduce((a,b)=>a+b,0)%2?-1:1;if(!P.has(y)||I.cmp(P.get(y),I.sc(v,s)))throw Error("IS");parity++}
let m=I.matrix(P,P),exact=Object.fromEntries(Object.entries(m).map(([k,v])=>[k,I.fmt(v)]));if(JSON.stringify(exact)!==JSON.stringify(prior.exact)||Object.keys(exact).some(k=>exact[k]!==receipt[k]))throw Error("integrals");
function acc(p,k,v){let x=I.plus(p.get(k)||A.zero,v);if(x[0])p.set(k,x);else p.delete(k)}
function pmul(a,b){let p=new Map;for(let [k,v]of a)for(let[l,w]of b){let x=A.D(k),y=A.D(l);acc(p,A.K(x.map((z,i)=>z+y[i])),I.mul(v,w))}return p}
function der(p,i){let s=new Map;for(let[k,v]of p){let x=A.D(k);if(x[i]){let c=x[i];x[i]--;acc(s,A.K(x),I.sc(v,c))}}return s}
let P2=pmul(P,P),cross={ov:prodMomentPeer(A,P2)};if(I.cmp(prolatePeer(A,[0,0,0,0],1),I.R(91)))throw Error("base overlap");
for(let i=0;i<2;i++)for(let inv of [1,-1])cross["n"+i+":"+inv]=prodMomentPeer(A,P2,i,inv);
for(let i=0;i<2;i++){let g=A.zero;for(let j=0;j<3;j++){let d=der(P,4*i+j);g=I.plus(g,prodMomentPeer(A,pmul(d,d)))}cross["g"+i]=g;let d=der(P,4*i+3);cross["r"+i]=prodMomentPeer(A,pmul(d,d))}
let crossStr=Object.fromEntries(Object.entries(cross).map(([k,v])=>[k,I.fmt(v)]));if(JSON.stringify(crossStr)!==JSON.stringify(receipt.cross))throw Error("cross");
let t=I.R(1),sum=t;for(let j=1;j<=320;j++){t=I.sc(t,30,j);sum=I.plus(sum,t)}let tail=I.sc(t,30,321-30),elo=I.div(I.R(1),I.plus(sum,tail)),ehi=I.div(I.R(1),sum);
const S=10n**100n,F=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),C=(n,d)=>-F(-n,d),to=x=>[F(x[0]*S,x[1]),C(x[0]*S,x[1])],up=(a,b)=>C(a*b,S),root=x=>{if(!x)return 0n;let q=x*S,a=1n<<BigInt((q.toString(2).length+1)>>1);while(true){let b=(a+q/a)>>1n;if(b>=a)return a*a===q?a:a+1n;a=b}};
let N=to(m.norm),D=[to(I.plus(m.bare,I.mul(m.exp,ehi)))[0],to(I.plus(m.bare,I.mul(m.exp,elo)))[1]],c=Object.fromEntries(Object.entries(cross).map(([k,v])=>[k,to(I.mul(v,ehi))[1]])),M=c.ov,s0=root(M),gs=[0,1].map(i=>root(c["g"+i])+root(c["r"+i])+s0),kin=C(gs[0]**2n+gs[1]**2n,2n*S),pair=C(2n*s0*gs[0],S),nu=Object.entries(c).filter(([k,v])=>k.startsWith("n")).reduce((a,[k,v])=>a+v,0n),con=C(16n*M,15n),cap=kin+pair+nu+con;
let norm=[N[0]-M,N[1]+M],E=[D[0]-cap,D[1]+cap];if(norm[0]<=0n||E[1]>=0n)throw Error("sign");
let lo=F(E[0]*S,norm[0]),hi=C(E[1]*S,norm[1]),upper=C(hi-S,10n**85n),lower=F(lo-S,10n**85n);
let oldS=10n**20n,le=(x,y)=>x<=BigInt(y)*oldS;for(let k in c)if(!le(c[k],receipt.crossUpper[k]))throw Error("cap");
if(!le(kin,receipt.kin)||!le(pair,receipt.pair)||!le(nu,receipt.nu)||!le(con,receipt.constant)||!le(cap,receipt.crossEnergyCap)||lo<BigInt(receipt.projectedRayleighShiftBounds[0])*oldS||hi>BigInt(receipt.projectedRayleighShiftBounds[1])*oldS)throw Error("bound");
if(upper!==BigInt(receipt.tripletUpperFemtoHa)||lower!==BigInt(receipt.trialMeanLowerFemtoHa))throw Error("tick");return {parity,witness:P.size,exact,cross:crossStr,N,D,c,kin,pair,nu,con,cap,norm,E,lo,hi,upper,lower}
}