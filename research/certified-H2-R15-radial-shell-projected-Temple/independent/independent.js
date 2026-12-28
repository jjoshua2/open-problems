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
const A=(()=>{const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){let r=a%b;a=b;b=r}return a}
function f(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]),sc=(a,n,d=1n)=>mul(a,f(n,d)),zero=f(0),one=f(1);
const num=a=>Number(a[0])/Number(a[1]),str=a=>a.join("/"),F=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a},df=n=>{let a=1n;for(let i=n;i>0;i-=2)a*=BigInt(i);return a};
function pow(a,n){return n<0?pow(div(one,a),-n):Array.from({length:n}).reduce(b=>mul(a,b),one)}
const K=a=>a.join(","),D=k=>k.split(",").map(Number);
function acc(A,k,v){let q=add(A.get(k)||zero,v);if(q[0])A.set(k,q);else A.delete(k)}
function poly(a,c=one){return new Map([[K(a),c]])}
function padd(a,b,c=one){for(let [k,v]of b)acc(a,k,mul(v,c));return a}
function pmul(a,b){let C=new Map;for(let [k,v]of a)for(let [l,w]of b){let x=D(k),y=D(l);acc(C,K(x.map((e,i)=>e+y[i])),mul(v,w))}return C}
function pscale(a,c){return new Map([...a].map(([k,v])=>[k,mul(v,c)]).filter(x=>x[1][0]))}
function M(a){let [x,y,z,r]=a;if((x|y|z)&1)return zero;let n=x+y+z;return mul(f(df(x-1)*df(y-1)*df(z-1),df(n+1)),f(F(n+r+2),2n**BigInt(n+r+1)))}
function integ(a){let v=zero;for(let [k,c]of a){let x=D(k);v=add(v,mul(c,mul(M(x.slice(0,4)),M(x.slice(4)))))}return v}
function grad(p,i){let a=new Map,j=(i<3?3:7),k=i<3?i:i+1;for(let [s,c]of p){let m=D(s);if(m[k]){let n=m.slice();n[k]--;acc(a,K(n),sc(c,m[k]))}if(m[j]){let n=m.slice();n[k]++;n[j]-=2;acc(a,K(n),sc(c,m[j]))}}return a}
function atomic(a,b){let v=zero;for(let i=0;i<6;i++)v=add(v,integ(pmul(grad(a,i),grad(b,i))));return sc(v,1,2)}
let transformCache=new Map,chargeCache=new Map,poleCache=new Map,kernelCache=new Map,Wcache=new Map;
function transform(a){let k=K(a);if(transformCache.has(k))return transformCache.get(k);let [x,y,z,r]=a;
let initMap=new Map;for(let n=0;n<=r;n++)for(let j=0;j<=n;j++)for(let k=0;k<2;k++)if(n+j+k===r){let coeff=f(F(r)*(BigInt(n+1)*F(n)/F(j)/F(n-j))*((r+n)%2?-1n:1n),4n**BigInt(j)*2n**BigInt(k));acc(initMap,String(n+2),coeff)}let init=[...initMap].map(([n,c])=>[Number(n),c]);if(r>8||r<0)throw Error("radial power");
let p=new Map(init.map(([n,c])=>[K([0,0,0,n]),c]));for(let [i,e] of [x,y,z].entries())for(let t=0;t<e;t++){let q=new Map;for(let [k,c]of p){let v=D(k);if(v[i]){let w=v.slice();w[i]--;acc(q,K(w),sc(c,v[i]))}let w=v.slice();w[i]++;w[3]++;acc(q,K(w),sc(c,v[3],2))}p=q}transformCache.set(k,p);return p}
function charge(a){let k=K(a);if(chargeCache.has(k))return chargeCache.get(k);let p=pscale(transform(a),f(-1));acc(p,K([0,0,0,0]),M(a));let s=zero;for(let [k,v]of p)if(D(k).slice(0,3).every(x=>x===0))s=add(s,v);if(s[0])throw Error("charge");chargeCache.set(k,p);return p}
function pole(n){if(poleCache.has(n))return poleCache.get(n);let p=new Map;if(n===1)p.set("0",one);else{let j=n-1;for(let [a,c]of pole(j)){a=Number(a);acc(p,String(a),sc(c,2*j-2-a,2*j));acc(p,String(a+1),sc(c,1,2*j))}}poleCache.set(n,p);return p}
function kernel(x,y,z,n){let k=K([x,y,z,n]);if(kernelCache.has(k))return kernelCache.get(k);let factor=f(F(2*x)*F(2*y),2n**BigInt(x+y)*F(x)*F(y)),res=[];
for(let rate of [0,2]){let p=new Map;if(rate){for(let a=1;a<=n;a++)for(let [b,c]of pole(a)){b=Number(b);acc(p,String(b-1),sc(c,-(2n**BigInt(b))))}}else p.set("-1",one);
for(let step of [...Array(x+y).fill(2),...Array(z).fill(1)]){let q=new Map;for(let [j,c]of p){j=Number(j);acc(q,String(j-step),sc(c,j));if(rate)acc(q,String(j+1-step),sc(c,-rate))}p=q}
let q=zero;for(let [j,c]of p)q=add(q,mul(c,pow(f(15),Number(j))));res.push(mul(q,factor))}
kernelCache.set(k,res);return res}
function W(a,b){let k=K([...a,...b]);if(Wcache.has(k))return Wcache.get(k);let res=[zero,zero];for(let [k,c]of charge(a))for(let [l,e]of charge(b)){let x=D(k),y=D(l),v=x.map((i,j)=>i+y[j]);if((v[0]|v[1])&1)continue;let [p,q]=kernel(v[0]/2,v[1]/2,v[2],v[3]),s=mul(c,e);if((x[0]+x[1]+x[2])&1)s=neg(s);res[0]=add(res[0],mul(s,p));res[1]=add(res[1],mul(s,q))}Wcache.set(k,res);return res}
function wint(p){let v=[zero,zero];for(let [k,c]of p){let a=D(k),b=W(a.slice(0,4),a.slice(4));v=v.map((x,i)=>add(x,mul(c,b[i])))}return v}
function matrix(a,b){let p=pmul(a,b),norm=integ(p),t=atomic(a,b),w=wint(p);return {norm,bare:add(t,w[0]),exp:w[1]}}
const unit=poly(Array(8).fill(0)),v=Array.from({length:8},(_,i)=>poly(Array.from({length:8},(_,j)=>i===j?1:0)));
const pvec=(off)=>[0,1,2].map(i=>pmul(v[off+i],padd(new Map(unit),v[off+3],f(1,4))));
const qvec=(off)=>[pmul(v[off],v[off+2]),pmul(v[off+1],v[off+2]),padd(padd(pmul(v[off+2],v[off+2]),pmul(v[off],v[off]),f(-1,2)),pmul(v[off+1],v[off+1]),f(-1,2))];
let p=pvec(0),pp=pvec(4),q=qvec(0),qq=qvec(4),prior=new Map(unit);
for(let i=0;i<3;i++){padd(prior,pmul(p[i],pp[i]),f(-41*(i===2?-2:1),100*3375));padd(prior,pmul(p[i],qq[i]),f(8*(i===2?-1:1),5*50625));padd(prior,pmul(q[i],pp[i]),f(-8*(i===2?-1:1),5*50625))}
let w=v.slice(4,7).map((x,i)=>padd(new Map(x),v[i],f(-1))),w2=new Map;for(let x of w)padd(w2,pmul(x,x));let w4=pmul(w2,w2),z2=pmul(w[2],w[2]),z4=pmul(z2,z2);
let p4=pscale(padd(padd(pscale(z4,f(35)),pmul(z2,w2),f(-30)),w4,f(3)),f(1,8));
for(let k of [...p4.keys()]){let x=D(k);if(x.slice(0,4).every(x=>!x)||x.slice(4).every(x=>!x))p4.delete(k)}
function expInterval(){let s=one,t=one;for(let i=1;i<=160;i++){t=sc(t,30,i);s=add(s,t)}return [div(one,add(s,t)),div(one,s)]}
let [elo,ehi]=expInterval();
function val(m){return [add(m.bare,mul(m.exp,m.exp[0]<0n?ehi:elo)),add(m.bare,mul(m.exp,m.exp[0]<0n?elo:ehi))]}
return {f,add,sub,mul,div,sc,zero,one,num,str,F,K,D,acc,poly,padd,pmul,pscale,M,integ,atomic,W,wint,matrix,prior,p4,unit,v,pvec,qvec,expInterval,val};})();
const R=(()=>{const S=10n**60n,ceil=(x,y)=>(x+y-1n)/y,up=(a,b)=>ceil(a*b,S),down=(a,b)=>a*b/S,rat=(a,b=1n)=>ceil(BigInt(a)*S,BigInt(b)),pow=(x,n)=>{let a=S;while(n--)a=up(a,x);return a},sqrt=x=>{let a=0n,b=S*10000000000n;while(b*b<x*S)b*=2n;while(b-a>1n){let m=(a+b)>>1n;if(m*m>=x*S)b=m;else a=m}return b},F=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a},B=(n,k)=>F(n)/(F(k)*F(n-k));
function expneg(x){let t=S,s=S;for(let i=1;i<=160;i++){t=down(t,x)/BigInt(i);s+=t}return ceil(S*S,s)}
function C(k){let sum=0n;for(let j=3;j<=2*k-1;j+=2)sum+=BigInt((2*k+3-j)*(j+1));return rat(16n*sum,BigInt((2*k+1)*2*(k+1)*(2*k+3))*BigInt((2*k+4)*(2*k+5)))}
function near(T,step,K){let R=15n*S,d=0n,w=0n,weighted=0n;let coeff=Array.from({length:K+1},(_,k)=>k<2?0n:C(k));
for(let i=0n;i<T;i+=step){let t=i+step;if(t>T)t=T;let x=ceil(t*t,225n*S),p=up(x,x),all=0n,rem=0n;for(let k=2;k<=K;k++){let term=up(coeff[k],p);all+=term;if(k>=3)rem+=term;p=up(p,x)}let tail=ceil(up(rat(8,15),p)*S,BigInt(2*K+3)*(S-x));all+=tail;rem+=tail;
let m=up(up(pow(t,5),expneg(2n*i)),t-i);m=ceil(m,225n);d+=up(m,rem);w+=up(m,all);let q=ceil(2n*pow(t,2)+pow(t,3),13n);weighted+=up(up(m,all),up(q,q))}
return {d,w,weighted}}
function gamma(n,T){let a=0n;for(let j=0;j<=n;j++)a+=ceil(pow(T,n-j)*F(n)/F(n-j),2n**BigInt(j+1));return up(a,expneg(2n*T))}
function mom(k){return rat(F(k+2),2n**BigInt(k+1))}
function oldTail(P,T,b){let d=15n*S-b,p=0n,nuc=0n,pair=0n;for(let k=0;k<P.length;k++){let w=P[k];if(!w)continue;p+=up(up(w,rat(8,15)),gamma(k+5,T));for(let i=0;i<=k;i++)nuc+=up(up(up(w,pow(d,i)),mom(k-i)),B(k,i)*S); // pair polynomial expand no subtraction rounding
let val=0n;for(let j=0;j<=k+2;j++){let f=F(k+2)/F(k+2-j),g=j<=k?F(k)/F(k-j):0n;val+=ceil(pow(d,k+2-j)*(3n*f-g),3n*2n**BigInt(j+1))}pair+=up(w,val)}
nuc=up(up(4n*b,expneg(2n*d)),nuc);pair=up(up(2n*b,expneg(2n*d)),pair);
return 4n*(ceil(p,225n)+3n*ceil(p*S,down(b,b))+2n*nuc+pair)}
// For t>=T< R: conditional radii u/t beta(3,3), difference radius w/t density (15x²−5x⁴)/4.
function tail(P,T,b){if(T>15n*S||T<10n*S)throw Error("T");
let p=0n;for(let k=0;k<P.length;k++)if(P[k])p+=up(up(P[k],rat(8,15)),gamma(k+5,T));
// ∫_0^t log((R+w)/|R-w|)dw <= (19/5)R when t<=2R, and +(11/10)(t−2R) otherwise.
// For t>=T, dividing by t² yields max at T or t=2R; derivative on tail negative.
let geom=ceil(rat(19,10)*S,down(T,T)); // bound divided by 2R
let momentN=up(rat(40,9),geom),momentPair=up(rat(5,2),geom);
return 2n*up(p,rat(1,225)+2n*momentN+momentPair)}
function conv(a,b){let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=up(a[i],b[j]);return c}
function prolate(k){let d=15n*S;let v=0n;for(let j=0;j<=k+2;j++){let f=F(k+2)/F(k+2-j),g=j<=k?F(k)/F(k-j):0n;v+=ceil(pow(d,k+2-j)*(3n*f-g),6n)}return up(v,expneg(d))}
function cross(P,p=0){let ans=0n;for(let k=0;k<P.length;k++){if(!P[k])continue;for(let i=0;i<=k;i++){let a=prolate(i),b=prolate(k-i);if(p){let b0=3n;a=ceil(a,b0**BigInt(p))+up(ceil(4n*b0**BigInt(3-p)*pow(15n*S,i),BigInt(3-p)),expneg(15n*S))}ans+=B(k,i)*up(P[k],up(a,b))}}return ans}
const max=(a,b)=>a>b?a:b;const min=(a,b)=>a<b?a:b;
function powlo(x,n){let a=S;while(n--)a=down(a,x);return a}
function qsup(a,b,groups,nx=80){let ans=0n;for(let j=0;j<nx;j++){let rlo=a*BigInt(j)/BigInt(nx),rhi=ceil(b*BigInt(j+1),BigInt(nx)),slo=a*BigInt(nx-j-1)/BigInt(nx),shi=ceil(b*BigInt(nx-j),BigInt(nx));
let rl=Array.from({length:5},(_,i)=>powlo(rlo,i)),ru=Array.from({length:5},(_,i)=>pow(rhi,i)),sl=Array.from({length:5},(_,i)=>powlo(slo,i)),su=Array.from({length:5},(_,i)=>pow(shi,i)),sum=0n;
for(let g of groups){let lo=0n,hi=0n;for(let f of g.F){let l=down(rl[f.i],sl[f.j]),u=up(ru[f.i],su[f.j]);if(f.sign>0){lo+=down(f.lo,l);hi+=up(f.hi,u)}else{lo-=up(f.hi,u);hi-=down(f.lo,l)}}let abs=max(-lo,hi);sum+=up(up(g.C,up(ru[g.l],su[g.m])),abs)}ans=max(ans,sum)}return ans}
function nearWeighted(T,K,groups){let step=rat(1,20),sum=0n,coeff=Array.from({length:K+1},(_,k)=>k<6?0n:C(k));for(let a=0n;a<T;a+=step){let b=min(T,a+step),x=ceil(b*b,225n*S),p=pow(x,6),f=0n;for(let k=6;k<=K;k++){f+=up(coeff[k],p);p=up(p,x)}f+=ceil(up(rat(8,15),p)*S,BigInt(2*K+3)*(S-x));let mass=ceil(up(up(pow(b,5),expneg(2n*a)),b-a),225n),q=qsup(a,b,groups);sum+=up(up(mass,f),pow(S+q,2))}return sum}
function pairSq(a,b){let a2=powlo(a,2),b2=pow(b,2),a5=powlo(a,5),b4=pow(b,4);let constant=ceil(rat(85,48)*S,a2)-(1125n*S*S)/(16n*b4); // subtract floor 5R²/(16b⁴)
if(b<=15n*S)return constant;
let d=b-15n*S,dy=(30n*S+d),k=0;while(d*(1n<<BigInt(k))<dy)k++;
let Log=rat(7*k,10);let logCoeff=ceil(up(up(d,30n*S+d),5n*b2-225n*S)*S,a5);let term=up(rat(5,480),up(logCoeff,Log));return constant+term}
function farW(a,b){let pp=pairSq(a,b),R=15n*S,den=pow(b,2),base=pp+rat(1,225)-2n*(S*S/max(225n*S,den));let d=max(0n,b-R);if(d===0n)return max(0n,base);let amin=max(a,R),a5=powlo(amin,5),a4=powlo(amin,4);
let Da=ceil(225n*pow(d,2)*S,a5)+ceil(102n*pow(d,3)*S,a5)+ceil(pow(d,3)*S,a4);return max(0n,base+4n*Da)}
function farWeighted(T,K,groups,Qenv){let step=rat(1,20),end=26n*S,sw=0n,sl=0n;for(let a=T;a<end;a+=step){let b=min(end,a+step),q=qsup(a,b,groups),w=pow(S+q,2),mass=up(up(up(rat(8,15),pow(b,5)),expneg(2n*a)),b-a);sw+=up(up(mass,w),farW(a,b));let f=0n;for(let k=2;k<=5;k++)f+=up(rat(1n,15n**BigInt(2*k+2)),up(C(k),pow(b,2*k)));let m=up(up(pow(b,5),expneg(2n*a)),b-a);sl+=up(up(m,w),f)}
let P=Qenv.slice();P[0]+=S;let P2=conv(P,P);let pm=0n;for(let j=0;j<P2.length;j++)pm+=up(up(P2[j],rat(8,15)),gamma(j+5,end));sw+=2n*up(pm,rat(1,225)+up(rat(40,9),rat(38,2250))+up(rat(5,2),rat(19,2250))); // valid crude from T=15
for(let j=0;j<P2.length;j++)for(let k=2;k<=5;k++)sl+=up(up(P2[j],rat(1n,15n**BigInt(2*k+2))),up(C(k),gamma(j+2*k+5,end)));return {sw,sl}}
function full(T,K,groups,Qenv,normP0){let near=nearWeighted(T,K,groups),far=farWeighted(T,K,groups,Qenv),delta=near+pow(sqrt(far.sw)+sqrt(far.sl),2),directRes=pow(sqrt(normP0)+sqrt(delta),2);return {near,...far,delta,directRes}}
return {S,ceil,up,down,rat,pow,sqrt,F,B,expneg,C,near,gamma,mom,tail,full,qsup,pairSq,farW,nearWeighted,farWeighted};})();
function normPeer(A,P){let gcd=(a,b)=>{a=a<0n?-a:a;while(b){let c=a%b;a=b;b=c}return a},den=1n;for(let v of P.values())den=den/gcd(den,v[1])*v[1];
const base=80,off=6,enc=x=>x.reduce((s,a)=>s*base+a+off,0),dec=(k)=>{let a=[];for(let j=0;j<8;j++){a.unshift(k%base-2*off);k=Math.floor(k/base)}if(k)throw Error('encoding');return a};
let groups=new Map();for(let[k,v]of P){let x=A.D(k);if(x.length!==8||x.some(e=>e<-4||e>23))throw Error('range');let tag=x.filter((_,i)=>i%4!==3).map(z=>z&1).join(''),g=groups.get(tag)||[];let n=enc(x);if(!Number.isSafeInteger(n))throw Error('safe');g.push([n,v[0]*(den/v[1])]);groups.set(tag,g)}
let bins=new Map(),pairs=0;for(let arr of groups.values()){for(let i=0;i<arr.length;i++){let [a,u]=arr[i];for(let j=i;j<arr.length;j++){let[b,v]=arr[j],k=a+b;if(!Number.isSafeInteger(k))throw Error('safe sum');bins.set(k,(bins.get(k)||0n)+u*v*(i===j?1n:2n));pairs++}}}
function mom(x){let [a,b,c,r]=x;if((a|b|c)&1)return A.zero;if(a<0||b<0||c<0||a+b+c+r<0)throw Error('singular moment');let k=a+b+c+r,angle=A.one,t=0;for(let e of [a,b,c])for(let j=1;j<=e/2;j++){angle=A.mul(angle,A.f(2*j-1,t+3));t+=2}let radial=A.f(A.F(k+2),2n**BigInt(k+1));return A.mul(angle,radial)}
let cache=new Map(),get=x=>{let k=x.join(',');if(!cache.has(k))cache.set(k,mom(x));return cache.get(k)};let ans=A.zero,rad=[];for(let[k,v]of bins)if(v){let x=dec(k),u=x.slice(0,4),w=x.slice(4);let n=A.mul(get(u),get(w));ans=A.add(ans,A.mul(A.f(v),n));let d=u.reduce((a,b)=>a+b,0),e=w.reduce((a,b)=>a+b,0),K=d+e+5;let val=A.mul(A.mul(A.f(v),n),A.f(2n**BigInt(K+1),A.F(K)));rad[K]=A.add(rad[K]||A.zero,val)}rad=Array.from({length:rad.length},(_,j)=>A.div(rad[j]||A.zero,A.f(den*den)));return{value:A.div(ans,A.f(den*den)),pairs,terms:bins.size,radial:rad}}
function prolatePeer(A,x,side,inv=0){let [i,j,k,r]=x;if(i%2||j%2)return A.zero;if(r<0||k<0||i<0||j<0)throw Error('power');const n=(i+j)/2,F=A.F,f=A.f,B=(n,k)=>F(n)/(F(k)*F(n-k)),p=(x,n)=>BigInt(x)**BigInt(n),df=n=>{let a=1n;for(let j=n;j>0;j-=2)a*=BigInt(j);return a};
let terms=new Map();function ins(a,b,v){let key=a+','+b;terms.set(key,A.add(terms.get(key)||A.zero,v))}
for(let u=0;u<=n;u++)for(let v=0;v<=n;v++)for(let z=0;z<=k;z++)for(let q=0;q<=r;q++){
// rho^n=(a²-R²)^n (R²-b²)^n/(4R²)^n; z^k=(side R²+a b)^k/(2R)^k; r^r=(a+side b)^r/2^r.
let num=B(n,u)*p(-225,n-u)*B(n,v)*p(225,n-v)*p(-1,v)*B(k,z)*p(side*225,k-z)*B(r,q)*p(side,q);let den=p(900,n)*p(30,k)*p(2,r),aa=2*u+z+r-q,bb=2*v+z+q,cf=A.mul(f(num,den),f(df(i-1)*df(j-1),df(i+j)));
if(inv){ins(aa+1,bb,A.mul(cf,f(1,30)));ins(aa,bb+1,A.mul(cf,f(-inv,30)))}else{ins(aa+2,bb,A.mul(cf,f(1,60)));ins(aa,bb+2,A.mul(cf,f(-1,60)))}
}
let sum=A.zero;for(let [s,c]of terms){let [a,b]=s.split(',').map(Number);if(b&1||!c[0])continue;let I=0n;for(let j=0;j<=a;j++)I+=F(a)/F(a-j)*15n**BigInt(a-j);sum=A.add(sum,A.mul(c,f(I*2n*p(15,b+1),b+1)))}return sum}
function prodMomentPeer(A,P,site=-1,inv=0){let mem=[new Map(),new Map()],M=(x,i)=>{let k=x.join(',');if(!mem[i].has(k))mem[i].set(k,prolatePeer(A,x,i===0?1:-1,i===site?inv:0));return mem[i].get(k)};let s=A.zero;for(let[k,c]of P){let x=A.D(k);s=A.add(s,A.mul(c,A.mul(M(x.slice(0,4),0),M(x.slice(4),1))))}return s}

function shellPeer(A,R,T,K,groups,Qenv,norm){
const S=R.S,ceil=R.ceil,up=R.up,pow=R.pow,step=S/20n,end=26n*S,max=(a,b)=>a>b?a:b,mi=(a,b)=>a<b?a:b;
let poly=Array(norm.radial.length).fill(A.zero);for(let k=norm.radial.length-1;k>=0;k--)for(let j=k;j>=0;j--)poly[j]=A.add(poly[j],A.mul(norm.radial[k],A.f(A.F(k),A.F(j)*2n**BigInt(k-j+1))));
if(A.str(poly[0])!==A.str(norm.value))throw Error("tail norm");
const B=10n**80n;
function exp80(x){let X=x*10n**20n,l=B,h=B,sl=B,sh=B;for(let j=1;j<=240;j++){l=l*X/(B*BigInt(j));h=ceil(h*X,B*BigInt(j));sl+=l;sh+=h}let tail=ceil(h*X,241n*B-X);return[B*B/(sh+tail),ceil(B*B,sl)]}
let cache=new Map;function tail(t){if(cache.has(t))return cache.get(t);let z=A.f(t,S),q=poly.reduceRight((s,x)=>A.add(A.mul(s,z),x),A.zero);if(q[0]<0n)throw Error("negative mass");let e=exp80(2n*t),lo=q[0]*e[0]/(q[1]*10n**20n),hi=ceil(q[0]*e[1],q[1]*10n**20n);cache.set(t,[lo,hi]);return[lo,hi]}
function root(x){if(!x)return 0n;let q=x*S,a=1n<<BigInt((q.toString(2).length+1)>>1);while(true){let b=(a+q/a)>>1n;if(b>=a)return a*a===q?a:a+1n;a=b}}
let directRes=0n,deltaShell=0n,crossUp=0n,pLo=0n,pHi=0n,rows=[],near=0n,sw=0n,sl=0n;
function acc(a,b,d){let x=tail(a),y=b===null?[0n,0n]:tail(b),l=max(0n,x[0]-y[1]),h=max(0n,x[1]-y[0]),rp=root(h),rd=root(d),res=ceil((rp+rd)**2n,S);pLo+=l;pHi+=h;deltaShell+=d;crossUp+=2n*ceil(rp*rd,S);directRes+=res;rows.push({a:String(a),b:b===null?"infinity":String(b),pLo:String(l),pHi:String(h),d:String(d),res:String(res)})}
let coeff=Array.from({length:K+1},(_,k)=>k<6?0n:R.C(k));
for(let a=0n;a<T;a+=step){let b=mi(a+step,T),x=ceil(b*b,225n*S);if(x>=S)throw Error("near convergence");let xp=pow(x,6),f=0n;for(let k=6;k<=K;k++){f+=up(coeff[k],xp);xp=up(xp,x)}f+=ceil(up(R.rat(8,15),xp)*S,BigInt(2*K+3)*(S-x));let mass=ceil(up(up(pow(b,5),R.expneg(2n*a)),b-a),225n),q=R.qsup(a,b,groups),d=up(up(mass,f),pow(S+q,2));near+=d;acc(a,b,d)}
for(let a=T;a<end;a+=step){let b=mi(a+step,end),q=R.qsup(a,b,groups),w=pow(S+q,2),mass=up(up(up(R.rat(8,15),pow(b,5)),R.expneg(2n*a)),b-a),v=up(up(mass,w),R.farW(a,b)),f=0n;for(let k=2;k<=5;k++)f+=up(R.rat(1n,15n**BigInt(2*k+2)),up(R.C(k),pow(b,2*k)));let m=up(up(pow(b,5),R.expneg(2n*a)),b-a),l=up(up(m,w),f);sw+=v;sl+=l;acc(a,b,ceil((root(v)+root(l))**2n,S))}
let q=Qenv.slice();q[0]+=S;let P2=Array(2*q.length-1).fill(0n);for(let i=0;i<q.length;i++)for(let j=0;j<q.length;j++)P2[i+j]+=up(q[i],q[j]);let pm=0n,l=0n;for(let j=0;j<P2.length;j++){pm+=up(up(P2[j],R.rat(8,15)),R.gamma(j+5,end));for(let k=2;k<=5;k++)l+=up(up(P2[j],R.rat(1n,15n**BigInt(2*k+2))),up(R.C(k),R.gamma(j+2*k+5,end)))}let v=2n*up(pm,R.rat(1,225)+up(R.rat(40,9),R.rat(38,2250))+up(R.rat(5,2),R.rat(19,2250)));sw+=v;sl+=l;acc(end,null,ceil((root(v)+root(l))**2n,S));
if(pLo>ceil(norm.value[0]*S,norm.value[1])||pHi<norm.value[0]*S/norm.value[1])throw Error("mass total");
return{near,sw,sl,pLo,pHi,deltaShell,crossUp,directRes,radial:poly.map(A.str),rowCount:rows.length,rows}
}
function run(A,R,C,N,row,shellFull){const fr=s=>A.f(...s.split("/").map(BigInt)),eq=(a,b)=>A.str(a)===A.str(b),same=(a,b)=>a.size===b.size&&[...a].every(([k,v])=>b.has(k)&&eq(v,b.get(k))),check=(ok,m)=>{if(!ok)throw Error(m)},P=new Map(row.witness.map(([k,v])=>[k,fr(v)])),v=A.v,p=A.pmul;
check(P.size===479,"witness");
for(let[k,c]of P){let x=A.D(k),y=[...x.slice(4),...x.slice(0,4)],sg=x.reduce((s,z,i)=>i%4!==3?s+z:s,0)%2?-1:1;check(P.has(A.K(y))&&eq(P.get(A.K(y)),A.sc(c,sg)),"combined parity")}
function action(P){let out=new Map;for(let [k,c]of P){let a=A.D(k);for(let off of [0,4]){let d=a[off]+a[off+1]+a[off+2],j=a[off+3],b=a.slice();b[off+3]--;A.acc(out,A.K(b),A.sc(c,d+j));b=a.slice();b[off+3]-=2;A.acc(out,A.K(b),A.sc(c,-j*(2*d+j+1),2));for(let k=off;k<off+3;k++)if(a[k]>=2){let b=a.slice();b[k]-=2;A.acc(out,A.K(b),A.sc(c,-a[k]*(a[k]-1),2))}}}return out}
let w=v.slice(4,7).map((x,i)=>A.padd(new Map(x),v[i],A.f(-1))),w2=new Map;for(let x of w)A.padd(w2,p(x,x));let z=w[2],z2=p(z,z),z3=p(z2,z),z4=p(z2,z2),z5=p(z3,z2);
let W2=A.pscale(A.padd(A.pscale(z2,A.f(3)),w2,A.f(-1)),A.f(1,2)),W3=A.pscale(A.padd(A.pscale(z3,A.f(5)),p(z,w2),A.f(-3)),A.f(-1,2)),W4=A.pscale(A.padd(A.padd(A.pscale(z4,A.f(35)),p(z2,w2),A.f(-30)),p(w2,w2),A.f(3)),A.f(1,8)),W5=A.pscale(A.padd(A.padd(A.pscale(z5,A.f(63)),p(z3,w2),A.f(-70)),p(z,p(w2,w2)),A.f(15)),A.f(-1,8));
let W=new Map;for(let[j,F]of [[2,W2],[3,W3],[4,W4],[5,W5]]){for(let k of [...F.keys()]){let x=A.D(k);if(x.slice(0,4).every(x=>!x)||x.slice(4).every(x=>!x))F.delete(k)}A.padd(W,F,A.f(1,15**(j+1)))}
let AP=action(P),P0=A.padd(new Map(AP),p(W,P)),norm=N(A,P0);check(eq(A.integ(p(P,AP)),A.atomic(P,P)),"atomic form");
let rank=x=>[x.slice(0,3).reduce((s,z)=>s+z,0),x.slice(4,7).reduce((s,z)=>s+z,0)],hkey=x=>A.K([x[0],x[1],x[2],0,x[4],x[5],x[6],0]),groups=new Map;for(let[k,v]of W){let x=A.D(k),[l,m]=rank(x),k0=l+","+m;let g=groups.get(k0)||{l,m,H:new Map,F:new Map};g.H.set(k,v);groups.set(k0,g)}for(let[k,v]of P){let x=A.D(k),[l,m]=rank(x);if(l+m===0)continue;let g=groups.get(l+","+m),h=g.H.get(hkey(x)),c=A.div(v,h),k0=x[3]+","+x[7];if(g.F.has(k0))check(eq(g.F.get(k0),c),"rank ratio");g.F.set(k0,c)}
let reconstruct=new Map([["0,0,0,0,0,0,0,0",A.one]]);for(let g of groups.values())for(let[k,v]of g.H)for(let[ij,f]of g.F){let x=A.D(k),[i,j]=A.D(ij);x[3]=i;x[7]=j;A.acc(reconstruct,A.K(x),A.mul(v,f))}check(same(reconstruct,P),"rank reconstruction");
const ab=x=>x<0n?-x:x,fixed=x=>R.rat(x[0],x[1]),gs=[...groups.values()].map(g=>{let c=A.zero;for(let v of g.H.values())c=A.add(c,A.f(ab(v[0]),v[1]));return {l:g.l,m:g.m,C:fixed(c),F:[...g.F].map(([k,x])=>{let[i,j]=A.D(k),n=ab(x[0]);return {i,j,sign:x[0]<0n?-1:1,lo:n*R.S/x[1],hi:R.rat(n,x[1])}})}});
let qe=[];for(let[k,c]of P){let x=A.D(k),a=x.slice(0,4).reduce((s,z)=>s+z,0),b=x.slice(4).reduce((s,z)=>s+z,0),n=a+b;if(!n)continue;let v=A.f(BigInt(a)**BigInt(a)*BigInt(b)**BigInt(b),BigInt(n)**BigInt(n));qe[n]=A.add(qe[n]||A.zero,A.mul(A.f(ab(c[0]),c[1]),v))}let Q=Array.from({length:qe.length},(_,i)=>fixed(qe[i]||A.zero));
let P2=p(P,P),cross={ov:C.prodMoment(A,P2)};check(eq(C.prolateMoment(A,[0,0,0,0],1),A.f(91)),"prolate overlap");for(let site=0;site<2;site++)for(let inv of [1,-1])cross["n"+site+":"+inv]=C.prodMoment(A,P2,site,inv);function der(p,i){let a=new Map;for(let[k,c]of p){let x=A.D(k);if(x[i]){let b=x.slice();b[i]--;A.acc(a,A.K(b),A.sc(c,x[i]))}}return a}
for(let site=0;site<2;site++){let z=A.zero;for(let i=0;i<3;i++){let p0=der(P,site*4+i);z=A.add(z,C.prodMoment(A,p(p0,p0)))}cross["g"+site]=z;let p0=der(P,site*4+3);cross["r"+site]=C.prodMoment(A,p(p0,p0))}
let c=Object.fromEntries(Object.entries(cross).map(([k,x])=>[k,R.up(fixed(x),R.expneg(30n*R.S))])),z0=R.sqrt(c.ov),gr=[0,1].map(i=>R.sqrt(c["g"+i])+R.sqrt(c["r"+i])),kin=R.ceil(gr.reduce((s,g)=>s+R.pow(g+z0,2),0n),2n),pair=2n*R.up(z0,gr[0]+z0),nu=Object.entries(c).filter(([k,v])=>k[0]==="n").reduce((s,[k,v])=>s+v,0n),crossE=kin+pair+nu+R.up(c.ov,R.rat(16,15));
let m=A.matrix(P,P);for(let k in m)check(eq(m[k],fr(row.exact[k])),"direct matrix");let [elo,ehi]=A.val(m),normLo=m.norm[0]*R.S/m.norm[1]-c.ov,normHi=R.rat(m.norm[0],m.norm[1])+c.ov,negLo=R.rat(-elo[0],elo[1]),negHi=(-ehi[0])*R.S/ehi[1];check(normLo>0n&&negHi>crossE,"norm and sign");let muNegLo=R.ceil((negLo+crossE)*R.S,normLo),muNegHi=(negHi-crossE)*R.S/normHi,gap=197342666666666666n*R.S/1000000000000000000n+muNegHi;check(gap>0n,"gap");
let rows=[];for(let [T,K]of [[14975,400]]){let rr=shellFull(A,R,R.rat(T,1000),K,gs,Q,norm),direct=rr.directRes,varUp=R.ceil(2n*direct*R.S,normLo),Lneg=muNegLo+R.ceil(varUp*R.S,gap);let sr=Object.fromEntries(Object.entries(rr).filter(([k])=>!["rows","radial","rowCount"].includes(k)).map(([k,v])=>[k,String(v)]));rows.push({T,K,...sr,radial:rr.radial,rowCount:rr.rowCount,shellRows:rr.rows,...Object.fromEntries(Object.entries({...c,kin,pair,nu,crossE,normLo,normHi,muNegLo,muNegHi,gap,direct,varUp,Lneg}).map(([k,v])=>[k,String(v)])),floorTotalTrillionths:String(-1000000000000n-R.ceil(Lneg,10n**48n))})}
return {P:P.size,AP:AP.size,W:W.size,P0:P0.size,norm:{value:A.str(norm.value),pairs:norm.pairs,terms:norm.terms,radialDensity:norm.radial.map(A.str)},cross:Object.fromEntries(Object.entries(cross).map(([k,v])=>[k,A.str(v)])),rows}}
const IA=integrator(); A.matrix=(p,q)=>IA.matrix(p,q);return run(A,R,{prolateMoment:prolatePeer,prodMoment:prodMomentPeer},normPeer,row,shellPeer);