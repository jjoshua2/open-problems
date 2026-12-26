function cross2(s,shapes,screen,frozen=null){
const Gsize=2048n,Mangle=256n,scale=10n**12n;
function isqrt(n){if(n<0n)throw Error('sqrt');if(n<2n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function sqrtUpTick(x){if(x[0]<0n||cmp(x,q(1))>0n)throw Error('sqrt domain');let num=x[0]*scale*scale,ceil=(num+x[1]-1n)/x[1],f=isqrt(ceil);return f*f<ceil?f+1n:f}
function ceilTick(x){return (x[0]*scale+x[1]-1n)/x[1]}
let lens=Array.from({length:Number(Gsize)+1},(_,i)=>{let t=q(i,Gsize);if(i===0)return scale;if(i===Number(Gsize))return 0n;let dy=D(S(q(1),t),q(16)),v=0n;for(let j=0;j<16;j++){let u=A(t,M(q(2*j+1,2),dy));v+=sqrtUpTick(S(q(1),pow(u,2)))}let a=ceilTick(M(D(q(4),pi[0]),M(dy,q(v,scale)))),b=ceilTick(S(q(1),t));return a<b?a:b});
for(let i=1;i<lens.length;i++)if(lens[i]>lens[i-1])lens[i]=lens[i-1];
let sinlo=Array.from({length:Number(Mangle)},(_,j)=>{let x=D(M(pi[0],q(j)),q(2n*Mangle)),x2=pow(x,2),t=x,v=q(0);for(let k=0;k<12;k++){v=A(v,t);t=D(M(N(t),x2),q((2*k+2)*(2*k+3)))}if(v[0]<0n&&j!==0)throw Error('sin');let z=low(pow(v,2),scale);return z});
function upperK(R,a,l,r){let m=cmp(a,l)<0n?S(l,a):cmp(a,r)>0n?S(a,r):q(0),den=pow(M(q(2),R),2),d0=D(pow(m,2),den),cross=D(M(q(4),M(a,l)),den),v=0n;for(let x of sinlo){let d=A(d0,M(cross,x));if(cmp(d,q(1))>=0n)continue;let i=isqrt(d[0]*Gsize*Gsize/d[1]);if(i<0n||i>=Gsize)throw Error('lens index');v+=lens[Number(i)]}return M(pow(R,2),q(v,Mangle*scale))}
let out=[];
for(let {shape}of shapes){let H=Hpoly(shape.u),mono=certMonotone(H,P("1.905"),shape.firstRootLo),cache=new Map;
function gl(s){let k=str(s);if(!cache.has(k))cache.set(k,low(Glo(H,s),10n**23n));return cache.get(k)}
for(let rs of s.R)for(let aa of s.aOverR){let R=P(rs),a=M(R,P(aa)),l=S(a,M(q(2),R)),r=A(a,M(q(2),R));if(cmp(r,P("1.905"))>0n){out.push({shape:shape.name,R:rs,aOverR:aa,reason:"outside frozen positive monotonic core"});continue}let sample=screen.find(v=>v.dim===2&&v.R===rs&&v.aOverR===aa&&v.best);if(!sample)throw Error("sample");let entry=frozen?.find(x=>x.shape===shape.name&&x.R===rs&&x.aOverR===aa),proposed=frozen?0:Math.ceil((sample.best.L*1.045+1e-9)*1e10),runs;
function cert(lam){let stack=[[l,r,0]],cells=0,depth=0,margin=null;while(stack.length){let[x,y,d]=stack.pop();cells++;depth=Math.max(depth,d);let g=gl(y);if(g[0]<=0n)throw Error("G");let z=S(M(lam,g),M(y,upperK(R,a,x,y)));if(z[0]>=0n){margin=margin===null?z:min(z,margin);continue}if(d>=18||cells>=12000)return{ok:false,cells,depth};let m=M(q(1,2),A(x,y));stack.push([x,m,d+1],[m,y,d+1])}return{ok:true,cells,depth,minMargin:str(low(margin,10n**23n))}}
for(let j=0;j<(frozen?1:8);j++){let lam=frozen?P(entry.lam):q(proposed,10000000000),c=cert(lam);if(c.ok){runs={lam,c,tries:frozen?entry.tries:j+1};break}proposed=Math.ceil(proposed*1.025+1)}
if(!runs)throw Error("certificate "+shape.name+rs+aa);out.push({shape:shape.name,R:rs,aOverR:aa,C:shape.C,lam:str(runs.lam),cert:runs.c,tries:runs.tries,mono});
}}
return {ratios:out,grid:{lensSize:String(Gsize),angles:String(Mangle),scale:String(scale),lens:lens.map(String),sinlo:sinlo.map(str)}}}