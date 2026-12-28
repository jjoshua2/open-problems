function replay(data,Q){
const n=data.orb.length, orbital=[], idx=new Map(), key=(s,k)=>[s,...k].join(":");
function add(s,k){let z=key(s,k);if(!idx.has(z)){idx.set(z,orbital.length);orbital.push({s,k})}}
for(let s=0;s<2;s++)for(let k of data.orb)add(s,k);
for(let s=0;s<2;s++)for(let k of data.orb)for(let d of [-1,1])add(s,k.map((v,j)=>v+d*Q[j]));
const bits=orbital.map((_,i)=>1n<<BigInt(i)), bIdx=new Map(bits.map((b,i)=>[b,i]));
function hop(src,d){let out=new Map(),actions=0;const tr=orbital.map(({s,k})=>idx.get(key(s,k.map((x,i)=>x+d*Q[i]))));for(let [w,z] of src){let rem=w;while(rem){let bit=rem&-rem,i=bIdx.get(bit),j=tr[i];rem^=bit;if(j===undefined)throw Error("closure");let b=bits[j];if(w&b)continue;let between=(bit>b?bit-b:b-bit)&~(bit|b), x=w&between,sign=1n;while(x){x&=x-1n;sign=-sign}let v=w^bit^b,a=out.get(v);if(!a){a=[0n,0n];out.set(v,a)}a[0]+=z[0]*sign;a[1]+=z[1]*sign*(orbital[i].s?-1n:1n);actions++}}return [out,actions]}
function moments(m){let nc=0n,ns=0n,nd=0n,nn=[0,0,0];for(let [a,b] of m.values()){let d=b-a;nc+=a*a;ns+=b*b;nd+=d*d;nn[0]+=a!==0n;nn[1]+=b!==0n;nn[2]+=d!==0n}return {nc,ns,nd,nn}}
let source=new Map(),N=0n;for(let i=0;i<data.states.length;i++){let w=BigInt(data.states[i]),c=BigInt(data.q[i]),x=w,up=0,dn=0,p=[0,0,0];while(x){let b=x&-x,o=orbital[bIdx.get(b)];if(!o)throw Error("index");x^=b;o.s?dn++:up++;o.k.forEach((v,j)=>p[j]+=v)}if(up!==7||dn!==7||p.some(Boolean)||source.has(w))throw Error("sector");N+=c*c;source.set(w,[c,c])}
if(N!==BigInt(data.N))throw Error("norm");
let [f,l1]=hop(source,1),m1=moments(f),[g,l2]=hop(f,-1),m2=moments(g),dot=[0n,0n];for(let [w,z] of source){let v=g.get(w)||[0n,0n];dot[0]+=z[0]*v[0];dot[1]+=z[1]*v[1]}if(dot[0]!==m1.nc||dot[1]!==m1.ns)throw Error("adjoint");
let hmask=((1n<<7n)-1n)*(1n+(1n<<BigInt(n)));if(hmask!==BigInt(data.states[0]))throw Error("HF");
let [hf]=hop(new Map([[hmask,[1n,1n]]]),1),[hg]=hop(hf,-1);return {Q,orb:orbital.length,N,l1,l2,size1:f.size,size2:g.size,m1,m2,dot,hf:{m1:moments(hf),m2:moments(hg)},mom:[{label:"charge",muNum:m1.nc,secondNum:m2.nc},{label:"spin",muNum:m1.ns,secondNum:m2.ns},{label:"spin-charge",muNum:m1.ns-m1.nc,secondNum:m2.nd}]}}
function bounds(rows){
let S=10n**45n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),sqrt=(a,b)=>{let n=a*S*S/b,lo=0n,hi=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m<=n)lo=m;else hi=m}return [lo,lo*lo*b===a*S*S?lo:lo+1n]},max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b,U=1496620532959661n,L=1496530000000000n,B=1615000000000000n,ep=U-L,den=B-L,eh=sqrt(ep,den)[1],pl=sqrt(den-ep,den)[0],T=10n**33n;
return rows.map(r=>{let m=r.mom.map(x=>{let a=BigInt(x.muNum),b=BigInt(x.secondNum),N=BigInt(r.N),d=14n*N,v=b*N-a*a,ml=F(a*S,d),mh=C(a*S,d),sh=sqrt(v,d*d)[1],err=C(2n*eh*sh,S),l=x.label==="spin-charge"?-14n*S:0n,h=14n*S,lo=max(l,ml-err-C(ep*(mh-l),den)),hi=min(h,mh+err+C(ep*(h-ml),den)),td=C((h-l)*eh,S),cl=max(l,ml-td),ch=min(h,mh+td);
if(l===0n){let z=F(pl*ml-eh*sh,S);if(z>0n)lo=max(lo,F(z*z,mh))}
return {label:x.label,lo:F(lo,T),hi:C(hi,T),cl:F(cl,T),ch:C(ch,T),ratio:F((ch-cl)*10n**12n,hi-lo),varNum:v,varDen:d*d}});return {Q:r.Q,m}})}
const fs=require("fs");let q=JSON.parse(fs.readFileSync(process.argv[2]));let rows=[[1,0,0],[1,1,0]].map(v=>replay(q,v));console.log(JSON.stringify({rows,bounds:bounds(rows)},(k,v)=>typeof v==="bigint"?String(v):v,2));
