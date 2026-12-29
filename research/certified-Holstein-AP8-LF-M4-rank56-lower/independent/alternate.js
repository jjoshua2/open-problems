function sha256(bytes){
const K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2]; // correct typo checked below
K[51]=0x34b0bcb5;
const h=new Int32Array([0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19]);const size=(bytes.length+9+63)&~63,b=new Uint8Array(size);b.set(bytes);b[bytes.length]=128;new DataView(b.buffer).setBigUint64(size-8,BigInt(bytes.length)*8n);
let w=new Int32Array(64),dv=new DataView(b.buffer),rot=(x,n)=>(x>>>n)|(x<<(32-n));
for(let p=0;p<size;p+=64){for(let i=0;i<16;i++)w[i]=dv.getInt32(p+4*i);for(let i=16;i<64;i++){let a=w[i-15],c=w[i-2];w[i]=(w[i-16]+(rot(a,7)^rot(a,18)^(a>>>3))+w[i-7]+(rot(c,17)^rot(c,19)^(c>>>10)))|0}let [a,b,c,d,e,f,g,j]=h;for(let i=0;i<64;i++){let t=(j+(rot(e,6)^rot(e,11)^rot(e,25))+((e&f)^((~e)&g))+K[i]+w[i])|0,u=((rot(a,2)^rot(a,13)^rot(a,22))+((a&b)^(a&c)^(b&c)))|0;j=g;g=f;f=e;e=(d+t)|0;d=c;c=b;b=a;a=(t+u)|0}let z=[a,b,c,d,e,f,g,j];for(let i=0;i<8;i++)h[i]=(h[i]+z[i])|0}
return [...h].map(x=>(x>>>0).toString(16).padStart(8,'0')).join('');
}
function banks(sha256){
const F=[1n,1n,2n,6n,24n,120n,720n],L=24576n;
const keyn=n=>n.reduce((s,x,i)=>s+x*7**i,0);let tuples4=[],tuples5=[],tuples6=[];
function rec(n,left,rank){if(n.length===8){if(rank===4||left===0)(rank===4?tuples4:rank===5?tuples5:tuples6).push(n.slice());return}for(let k=0;k<=left;k++)rec([...n,k],left-k,rank)}
rec([],4,4);rec([],5,5);rec([],6,6);
function tmeta(t){return {tuple:t,map:new Map(t.map((n,i)=>[keyn(n),i])),rank:t.map(n=>n.reduce((s,x)=>s+x,0)),fac:t.map(n=>n.reduce((s,x)=>s*F[x],1n))}}
let m4=tmeta(tuples4),m5=tmeta(tuples5),m6=tmeta(tuples6);
let masks=[],occ={},adj={},hops=0,seam=0;
for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)for(let d=c+1;d<8;d++){let m=(1<<a)|(1<<b)|(1<<c)|(1<<d);masks.push(m);occ[m]=[a,b,c,d]}masks.sort((a,b)=>a-b);
for(let m of masks){adj[m]=[];for(let [i,v]of occ[m].entries())for(let step of[-1,1]){let w=(v+step+8)%8;if(occ[m].includes(w))continue;let rem=occ[m].filter(x=>x!==v),j=rem.filter(x=>x<w).length,wrap=Math.abs(v-w)===7;if((i+j+(wrap?1:0))%2)throw Error('CAR');hops++;if(wrap)seam++;adj[m].push(m^(1<<v)^(1<<w))}}
function chart(meta){let T=meta.tuple.length,key=(m,t)=>m*T+t,map=new Map,reps=[],sizes=[];
function trans(m,t,dir,shift){let n=Array(8).fill(0),v=0;for(let i=0;i<8;i++){let j=(dir*i+shift+8)%8;v|=(m>>i&1)<<j;n[j]=meta.tuple[t][i]}return[v,meta.map.get(keyn(n))]}
for(let m of masks)for(let t=0;t<T;t++){if(map.has(key(m,t)))continue;let q=reps.length,re=[key(m,t)],seen=new Set(re);reps.push([m,t]);for(let i=0;i<re.length;i++){let a=Math.floor(re[i]/T),b=re[i]%T;for(let [dir,s]of[[1,1],[-1,0]]){let [x,y]=trans(a,b,dir,s),id=key(x,y);if(!seen.has(id)){seen.add(id);re.push(id)}}}sizes.push(re.length);for(let k of re)map.set(k,q)}return {reps,sizes,map,key,G:reps.map(([m,t],i)=>Number(BigInt(sizes[i])*720n/meta.fac[t])),rank:reps.map(([m,t])=>meta.rank[t])}}
let c4=chart(m4),c5=chart(m5),c6=chart(m6),N=c4.reps.length;
if(N!==2253||c5.reps.length!==3510||c4.map.size!==34650||c5.map.size!==55440||c6.reps.length!==7620||c6.map.size!==120120)throw Error('chart');
function choose(n,j){return F[n]/(F[j]*F[n-j])}
let one=new Map;for(let m=0;m<=6;m++)for(let n=0;n<=4;n++)for(let v of[-3,0,3]){let p=0n,d=1n;if(v===0)p=BigInt(m===n);else{d=2n**BigInt(m+n)*F[n];for(let j=0;j<=Math.min(m,n);j++){let sg=(n-j)%2?-1n:1n;p+=sg*choose(m,j)*(F[n]/F[n-j])*BigInt(v)**BigInt(m+n-2*j)*2n**BigInt(2*j)}}one.set(m+7*n+35*(v===-3?0:v===0?1:2),[p,d])}
let cache=new Map;
function expand(t,vs,r5){let id=(r5? r5-4:0)+3*(t+495*vs.reduce((s,v,i)=>s+(v===-3?0:v===0?1:2)*3**i,0));if(cache.has(id))return cache.get(id);let n=tuples4[t],dest=n.slice(),non=[];for(let i=0;i<8;i++)if(vs[i])non.push(i);let cap=(r5||4)-n.reduce((s,x,i)=>s+(vs[i]?0:x),0),out=[];
function go(j,left,p,d){if(j===non.length){if(p&&(!r5||left===0)){if((p*L)%d)throw Error('scale');let k=(r5===6?m6:r5===5?m5:m4).map.get(keyn(dest));if(k===undefined)throw Error('tuple');out.push([k,Number(p*L/d)])}return}let i=non[j],v=vs[i],k=vs[i]===-3?0:2;for(let x=0;x<=left;x++){let [a,b]=one.get(x+7*n[i]+35*k);if(!a)continue;dest[i]=x;go(j+1,left-x,p*a,d*b)}}go(0,cap,1n,1n);cache.set(id,out);return out}
const disp=(m,n)=>Array.from({length:8},(_,i)=>3*((n>>i&1)-(m>>i&1)));
let C=Array.from({length:N},()=>new Map),D=Array.from({length:3},()=>Array.from({length:N},()=>new Map)),B=Array.from({length:c5.reps.length},()=>new Map),B6=Array.from({length:c6.reps.length},()=>new Map),counts=[0,0,0,0];
const accum=(A,i,j,v)=>{let r=A[i],z=(r.get(j)||0)+v;if(!Number.isSafeInteger(z))throw Error('accum');if(z)r.set(j,z);else r.delete(j)};
for(let [j,[m,t]]of c4.reps.entries()){
let w=c4.sizes[j];for(let target of adj[m]){let v=disp(m,target);for(let [td,k]of expand(t,v,false)){accum(C,c4.map.get(c4.key(target,td)),j,-w*k);counts[0]++}for(let[td,k]of expand(t,v,5)){accum(B,c5.map.get(c5.key(target,td)),j,-w*k);counts[2]++}for(let[td,k]of expand(t,v,6)){accum(B6,c6.map.get(c6.key(target,td)),j,-w*k);counts[3]++}}
let paths=new Map;for(let y of adj[m])for(let target of adj[y])paths.set(target,(paths.get(target)||0)+1);
for(let [target,mult]of paths){let b=(m^target).toString(2).replace(/0/g,'').length/2;for(let [td,k]of expand(t,disp(m,target),false)){accum(D[b],c4.map.get(c4.key(target,td)),j,w*k*mult);counts[1]++}}}
function divide(A,c){for(let i=0;i<A.length;i++)for(let[j,v]of A[i]){if(v%c.sizes[i])throw Error('invariant divide');A[i].set(j,v/c.sizes[i])}}
divide(C,c4);for(let d of D)divide(d,c4);divide(B,c5);divide(B6,c6);
function hash(A){let nnz=A.reduce((s,r)=>s+r.size,0),bytes=new Uint8Array((A.length+1+2*nnz)*8),dv=new DataView(bytes.buffer),pos=0;
function write(x){if(!Number.isSafeInteger(x))throw Error('hash safe');dv.setBigInt64(pos,BigInt(x),true);pos+=8}
let ptr=0;for(let r of A){write(ptr);ptr+=r.size}write(ptr);for(let r of A)for(let k of [...r.keys()].sort((a,b)=>a-b))write(k);for(let r of A)for(let k of [...r.keys()].sort((a,b)=>a-b))write(r.get(k));return {nnz,sha:sha256(bytes)}}
function weighted(A,G){return A.map((r,i)=>new Map([...r].map(([j,v])=>{let x=v*G[i];if(!Number.isSafeInteger(x))throw Error('weighted');return[j,x]})))}
function sym(A){for(let i=0;i<A.length;i++)for(let[j,v]of A[i])if(A[j].get(i)!==v)throw Error('sym')}
function gram(A,G){let norm=Array(N).fill(0n);for(let i=0;i<A.length;i++)for(let[j,v]of A[i])norm[j]+=BigInt(v)*BigInt(v)*BigInt(G[i]);let bound=norm.reduce((a,b)=>a>b?a:b);if(bound>=2n**53n)throw Error('gram guard');
let P=Array.from({length:N},()=>new Map);for(let i=0;i<A.length;i++){let row=[...A[i]];for(let[j,v]of row)for(let[k,w]of row)accum(P,j,k,v*w*G[i])}for(let i=0;i<N;i++)if(BigInt(P[i].get(i)||0)!==norm[i])throw Error('Gram norm');sym(P);return {P,bound:String(bound)}}
let CF=weighted(C,c4.G),DF=D.map(x=>weighted(x,c4.G));sym(CF);for(let d of DF)sym(d);let {P:C2,bound:b1}=gram(C,c4.G),{P:B52,bound:b2}=gram(B,c5.G),{P:B62,bound:b3}=gram(B6,c6.G);
let hashes=[hash(C),...D.map(hash),hash(B),hash(B6),hash(C2),hash(B52),hash(B62)];
return {CF,DF,C2,B52,B62,G:c4.G,rank:c4.rank,summary:{N,rank5:c5.reps.length,rank6:c6.reps.length,hops,seam,counts,hashes,bounds:[b1,b2,b3]}}
}
function certify(B,sha256){
const N=B.G.length,S=10n**50n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
const q=(a,b=1n)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))],add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(a,b)=>add(a,neg(b));
function mul([a,b],[c,d]){let x=[a*c,a*d,b*c,b*d];return[fl(x.reduce((a,b)=>a<b?a:b),S),ce(x.reduce((a,b)=>a>b?a:b),S)]}
function div(a,[b,c]){if(b<=0n)throw Error('den');return mul(a,[fl(S*S,c),ce(S*S,b)])}
let t=q(1),e=t;for(let i=1;i<=80;i++){t=div(mul(t,q(9,4)),q(i));e=i%2?sub(e,t):add(e,t)}t=div(mul(t,q(9,4)),q(81));e=[e[0]-t[1],e[1]];let e2=mul(e,e),d5=[q(2673748n,1000000n)[0],q(2673750n,1000000n)[1]],d6=add(d5,q(1)),d7=add(d6,q(1)),L=q(24576),L2=q(24576n**2n);
let aC=div(e,L),aD=[q(1),e,e2].map(v=>neg(div(v,mul(L,d7)))),aC2=div(e2,mul(L2,d7)),aB=neg(div(mul(q(2),e2),mul(L2,mul(d5,d7)))),aB6=neg(div(e2,mul(L2,mul(d6,d7))));
const mem=new ArrayBuffer(8),fa=new Float64Array(mem),ua=new Uint32Array(mem);fa[0]=1;if(ua[1]!==0x3ff00000)throw Error('endianness');
function up(x){if(!Number.isFinite(x))throw Error('finite');if(x===0)return Number.MIN_VALUE;fa[0]=x;if(x>0){ua[0]++;if(ua[0]===0)ua[1]++}else{if(ua[0]===0)ua[1]--;ua[0]--}return fa[0]}
const dn=x=>-up(-x);
function compare(x,p){fa[0]=x;let hi=ua[1],low=ua[0],sign=hi>>>31?-1n:1n,eb=(hi>>>20)&2047,frac=(BigInt(hi&0xfffff)<<32n)|BigInt(low);let a=sign*(eb===0?frac:frac+(1n<<52n)),exp=(eb===0?-1022:eb-1023)-52;let z=exp>=0?(a<<BigInt(exp))*S-p:a*S-(p<<BigInt(-exp));return z<0n?-1:z>0n?1:0}
function toDouble([l,h]){let x=Number(l)/Number(S),y=Number(h)/Number(S);while(compare(x,l)>0)x=dn(x);while(compare(y,h)<0)y=up(y);return[x,y]}
let lo=new Float64Array(N*N),hi=new Float64Array(N*N);
for(let i=0;i<N;i++){let [l,h]=toDouble(mul(q(B.G[i]),add(q(B.rank[i]-9),q(119,10))));lo[i*N+i]=l;hi[i*N+i]=h}
function bank(A,coef){let [l,h]=toDouble(coef);for(let i=0;i<N;i++)for(let [j,v]of A[i]){if(!Number.isSafeInteger(v))throw Error('bank integer');let p=i*N+j,x=dn(v*(v>=0?l:h)),y=up(v*(v>=0?h:l));lo[p]=dn(lo[p]+x);hi[p]=up(hi[p]+y)}}
bank(B.CF,aC);for(let j=0;j<3;j++)bank(B.DF[j],aD[j]);bank(B.C2,aC2);bank(B.B52,aB);bank(B.B62,aB6);
let maxwidth=0;for(let i=0;i<N;i++)for(let j=0;j<=i;j++){let p=i*N+j,r=j*N+i,l=Math.max(lo[p],lo[r]),h=Math.min(hi[p],hi[r]);if(l>h||!Number.isFinite(l)||!Number.isFinite(h))throw Error('enclosure');lo[p]=lo[r]=l;hi[p]=hi[r]=h;maxwidth=Math.max(maxwidth,h-l)}
// Cholesky of midpoint minus G/20; numerical proposal only. Store packed row-major lower triangle as Float64.
const pidx=(i,j)=>i*(i+1)/2+j,ntri=N*(N+1)/2;let chol=new Float64Array(ntri);
for(let i=0;i<N;i++){let ip=i*(i+1)/2;for(let j=0;j<=i;j++){let jp=j*(j+1)/2,m=i*N+j,s=(lo[m]+hi[m])*.5-(i===j?B.G[i]/20:0);for(let k=0;k<j;k++)s-=chol[ip+k]*chol[jp+k];if(i===j){if(!(s>0))throw Error('proposal not SPD '+i+' '+s);chol[ip+j]=Math.sqrt(s)}else chol[ip+j]=s/chol[jp+j]}}
const Q=262144,Q2=Q*Q;let maxz=0,maxnorm=0n,fb=new Uint8Array(ntri*8),fdv=new DataView(fb.buffer);
for(let i=0;i<N;i++){let norm=0n,ip=i*(i+1)/2;for(let j=0;j<=i;j++){let k=ip+j,z=Math.round(chol[k]*Q);if(!Number.isSafeInteger(z))throw Error('factor rounding');chol[k]=z;maxz=Math.max(maxz,Math.abs(z));let b=BigInt(z);norm+=b*b;fdv.setBigInt64(k*8,b,true)}if(norm>maxnorm)maxnorm=norm}
if(maxnorm>=2n**53n)throw Error('exact dot bound');
let fhash=sha256(fb),err=new Float64Array(N),maxcell=0;let maxdot=0;
for(let i=0;i<N;i++){let ip=i*(i+1)/2;for(let j=0;j<=i;j++){let jp=j*(j+1)/2,dot=0;for(let k=0;k<=j;k++)dot+=chol[ip+k]*chol[jp+k];
if(!Number.isSafeInteger(dot))throw Error('dot safe');maxdot=Math.max(maxdot,Math.abs(dot));let x=dot/Q2,p=i*N+j,l=dn(lo[p]-x),h=up(hi[p]-x);
if(i===j){let [rl,rh]=toDouble(q(B.G[i],20));l=dn(l-rh);h=up(h-rl)}
let cell=Math.ceil(up(Math.max(Math.abs(l),Math.abs(h))*1e9));if(!Number.isSafeInteger(cell))throw Error('cell safe');maxcell=Math.max(maxcell,cell);err[i]+=cell;if(i!==j)err[j]+=cell;if(!Number.isSafeInteger(err[i])||!Number.isSafeInteger(err[j]))throw Error('row exact')}
}
let minmargin=null,worst=-1,maxerr=0;for(let i=0;i<N;i++){let m=BigInt(B.G[i])*1000000000n-20n*BigInt(err[i]);if(m<=0n)throw Error('residual fail '+i+' '+m);if(minmargin===null||m<minmargin)minmargin=m;maxerr=Math.max(maxerr,err[i]);if(worst<0||BigInt(err[i])*BigInt(B.G[worst])>BigInt(err[worst])*BigInt(B.G[i]))worst=i}
return {summary:B.summary,intervals:{S:String(S),e:e.map(String),d5:d5.map(String),d6:d6.map(String),aC:aC.map(String),aD:aD.map(a=>a.map(String)),aC2:aC2.map(String),aB:aB.map(String),aB6:aB6.map(String),d7:d7.map(String)},maxwidth,Q,maxz,maxnorm:String(maxnorm),factorPackedSha256:fhash,maxcell,maxdot,maxerr,worst,worstG:B.G[worst],worstErr:err[worst],minmargin:String(minmargin)}
}
const b=banks(sha256);const r=certify(b,sha256);console.log(JSON.stringify(r,(_,v)=>typeof v==="number"?String(v):v,2));
