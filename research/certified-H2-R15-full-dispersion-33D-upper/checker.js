const abs=x=>x<0n?-x:x;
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
return {f,add,sub,mul,div,sc,zero,one,num,str,F,K,D,acc,poly,padd,pmul,pscale,M,integ,atomic,W,wint,matrix,prior,p4,unit,v,pvec,qvec,expInterval,val};