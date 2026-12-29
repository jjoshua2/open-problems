function sha1(s){const n=s.length,sz=Math.ceil((n+9)/64)*64,b=new Uint8Array(sz);for(let i=0;i<n;i++){let a=s.charCodeAt(i);if(a>127)throw Error('ASCII');b[i]=a}b[n]=128;let dv=new DataView(b.buffer);dv.setUint32(sz-4,n*8,false);let h=[0x67452301,0xefcdab89,0x98badcfe,0x10325476,0xc3d2e1f0],w=new Int32Array(80),rot=(x,n)=>(x<<n)|(x>>>(32-n));for(let o=0;o<sz;o+=64){for(let j=0;j<16;j++)w[j]=dv.getInt32(o+4*j,false);for(let j=16;j<80;j++)w[j]=rot(w[j-3]^w[j-8]^w[j-14]^w[j-16],1);let[a,c,d,e,f]=h;for(let j=0;j<80;j++){let k=j<20?0x5a827999:j<40?0x6ed9eba1:j<60?0x8f1bbcdc:0xca62c1d6,fn=j<20?(c&d)|(~c&e):j<40?c^d^e:j<60?(c&d)|(c&e)|(d&e):c^d^e;let t=(rot(a,5)+fn+f+k+w[j])|0;f=e;e=d;d=rot(c,30);c=a;a=t}for(let [i,v] of [a,c,d,e,f].entries())h[i]=(h[i]+v)|0}return h.map(x=>(x>>>0).toString(16).padStart(8,'0')).join('')}
function run(qs,old){
const D=10n**12n,B=2n*D,G=1148912529310n,N=30,oldZ=BigInt(old.Z),oldH=BigInt(old.H),t0=Date.now();
const q=qs.map(BigInt),vac="\0".repeat(N),arr=[vac],ix=new Map([[vac,0]]),levels=[1];let prev=0;
function neighbors(s){const a=s.charCodeAt(0),rest=s.slice(1);return [s.slice(1)+s.charAt(0),s.charAt(N-1)+s.slice(0,N-1),String.fromCharCode(a+1)+rest,a?String.fromCharCode(a-1)+rest:null]}
function guard(){if(Date.now()-t0>580000||arr.length>1600000)throw Error('cap')}
for(let i=1;i<=19;i++){let end=arr.length;for(let j=prev;j<end;j++){if(!(j&16383))guard();for(let k of neighbors(arr[j]))if(k!==null&&!ix.has(k)){ix.set(k,arr.length);arr.push(k)}}prev=end;levels.push(arr.length)}
const n17=levels[17],n18=levels[18],n19=levels[19];if(n17!==361639||n18!==731008||n19!==1475571||q.length!==n17)throw Error('census');
const f=[1n];for(let i=1;i<=19;i++)f.push(f[i-1]*BigInt(i));const ranks=new Uint8Array(n19),orig=new Uint8Array(n19);
function weight(s){let p=1n;for(let i=0;i<N;i++)p*=f[s.charCodeAt(i)];if(f[19]%p)throw Error('weight');return f[19]/p}
for(let j=0;j<n19;j++){let s=arr[j];orig[j]=s.charCodeAt(0);let n=0;for(let i=0;i<N;i++)n+=s.charCodeAt(i);ranks[j]=n}
function idx(s,lim){let x=ix.get(s);if(x===undefined||x>=lim)throw Error('incomplete forward');return x}
let h=new Array(n18).fill(0n);
for(let j=0;j<n17;j++){if(!(j&16383))guard();let v=q[j],a=BigInt(orig[j]),n=BigInt(ranks[j]),[l,r,u,d]=neighbors(arr[j]);h[j]+=D*n*v;h[idx(l,n18)]-=B*v;h[idx(r,n18)]-=B*v;h[idx(u,n18)]-=2n*G*(a+1n)*v;if(d!==null)h[idx(d,n18)]-=2n*G*v}
let Z=0n,H=0n,R=0n,leak=0n,d=new Array(n18);
for(let j=0;j<n18;j++){let w=weight(arr[j]),v=q[j]??0n,x=h[j];d[j]=oldZ*x-oldH*v;Z+=w*v*v;H+=w*v*x;R+=w*x*x;if(j>=n17)leak+=w*x*x}
if(Z!==19n*oldZ||H!==19n*oldH||R!==19n*BigInt(old.R)||leak!==19n*BigInt(old.leak))throw Error('old control');
let C0=new Array(n19).fill(0n),CU=new Array(n19).fill(0n),CD=new Array(n19).fill(0n);
// C0 from same-total sources, CU from source with total one below target, CD from source with total one above.
for(let j=0;j<n18;j++){if(!(j&16383))guard();let v=d[j],a=BigInt(orig[j]),n=BigInt(ranks[j]);if(!v)continue;let [l,r,u,b]=neighbors(arr[j]);C0[j]+=D*n*v;C0[idx(l,n19)]-=B*v;C0[idx(r,n19)]-=B*v;CU[idx(u,n19)]-=2n*G*(a+1n)*v;if(b!==null)CD[idx(b,n19)]-=2n*G*v}
const K=20,M=()=>Array.from({length:K},()=>Array(K).fill(0n)),g=M(),hh=M(),rr=M();g[0][0]=Z;hh[0][0]=H;rr[0][0]=R;let active=0,exterior=0;
for(let j=0;j<n19;j++){if(!(j&16383))guard();let w=weight(arr[j]),v=q[j]??0n,x=h[j]??0n,y=d[j]??0n,i=ranks[j]+1;
if(y){g[0][i]+=w*v*y;g[i][i]+=w*y*y;hh[0][i]+=w*x*y}
let parts=[];if(CU[j])parts.push([i-1,CU[j]]);if(C0[j])parts.push([i,C0[j]]);if(CD[j])parts.push([i+1,CD[j]])
if(parts.length){active++;if(j>=n18)exterior++}
for(let [a,va] of parts){if(a<1||a>=K)throw Error('rank');if(y)hh[i][a]+=w*y*va;rr[0][a]+=w*x*va;for(let [b,vb] of parts)rr[a][b]+=w*va*vb}
}
for(let a=1;a<K;a++){g[a][0]=g[0][a];hh[a][0]=hh[0][a];rr[a][0]=rr[0][a];for(let b=1;b<K;b++){if(hh[a][b]!==hh[b][a]||rr[a][b]!==rr[b][a])throw Error('symmetry')}}
if(g[0].slice(1).reduce((a,b)=>a+b,0n)!==0n)throw Error('orthogonality');
return {levels,active,exterior,scaleB:String(B),Z:String(Z),H:String(H),R:String(R),leak:String(leak),g:g.map(r=>r.map(String)),h:hh.map(r=>r.map(String)),r:rr.map(r=>r.map(String)),seconds:(Date.now()-t0)/1000};
}
function scoreFixed(bank,old,author){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a},Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let k=gcd(n,d);return[n/k,d/k]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),fmt=a=>a.map(String),from=a=>Q(BigInt(a[0]),BigInt(a[1])),cmp=(a,b)=>{let t=a[0]*b[1]-b[0]*a[1];return t<0n?-1:t>0n?1:0},floor=(a,s)=>{let n=a[0]*s,d=a[1];return n>=0n?n/d:-((-n+d-1n)/d)},ceil=(a,s)=>-floor(neg(a),s),ticks=(a,s)=>[String(floor(a,s)),String(ceil(a,s))];
const B=BigInt(bank.scaleB),Z=BigInt(bank.Z),oldZ=BigInt(old.Z),eb=Q(old.H,B*oldZ),beta=Q(-309,100),M=[bank.g,bank.h,bank.r].map(A=>A.map(row=>row.map(BigInt))),scales=[Z,Z*B,Z*B*B];
const expected=author.arms;
function quadratic(A,k,l){let c0=Q(A[0][0],k),c1=Q(0),c2=Q(0);for(let i=1;i<20;i++){c1=add(c1,mul(Q(A[0][i],k),l[i-1]));for(let j=1;j<20;j++)if(A[i][j])c2=add(c2,mul(Q(A[i][j],k),mul(l[i-1],l[j-1])))}return[c0,c1,c2]}
function form(A,x){return add(add(A[0],mul(Q(2),mul(x,A[1]))),mul(sq(x),A[2]))}
function values(A,x){let [N,H,R]=A.map(a=>form(a,x));if(N[0]<=0n)throw Error('norm');let mean=div(H,N),v=sub(div(R,N),sq(mean)),gap=sub(beta,mean);if(v[0]<0n||gap[0]<=0n)throw Error('pole');return{mean,variance:v,lower:sub(mean,div(v,gap)),norm:N}}
let base=values(M.map((A,j)=>[Q(A[0][0],scales[j]),Q(0),Q(0)]),Q(0)),out=[];
if(JSON.stringify(Object.fromEntries(Object.entries(base).map(([k,v])=>[k,fmt(v)])))!==JSON.stringify(author.baseline))throw Error('old score')
for(let j=0;j<2;j++){let arm=expected[j],l=Array.from({length:19},(_,n)=>j?div(Q(1,B*oldZ),sub(Q(n,2),eb)):Q(1,B*oldZ));
if(JSON.stringify(l.map(fmt))!==JSON.stringify(arm.lambda))throw Error('lambda');
let A=M.map((a,i)=>quadratic(a,scales[i],l));for(let i=0;i<3;i++)if(JSON.stringify(A[i].map(fmt))!==JSON.stringify(arm[['G','H','R'][i]]))throw Error('quadratic');
let [GG,HH,RR]=A,K=GG.map((a,i)=>sub(mul(beta,a),HH[i])),N=HH.map((a,i)=>sub(mul(beta,a),RR[i])),c=[sub(mul(N[1],K[0]),mul(N[0],K[1])),sub(mul(N[2],K[0]),mul(N[0],K[2])),sub(mul(N[2],K[1]),mul(N[1],K[2]))];
if(JSON.stringify(c.map(fmt))!==JSON.stringify(arm.stationary))throw Error('stationary');
let x=from(arm.coefficient),v=values(A,x),score=Object.fromEntries(Object.entries(v).map(([k,v])=>[k,fmt(v)]));if(JSON.stringify(score)!==JSON.stringify(arm.values))throw Error('score');
let edge=Q(1,2n**41n),evald=t=>add(c[0],add(mul(c[1],t),mul(c[2],sq(t)))),sign=(a)=>cmp(a,Q(0)),bracket=[sign(evald(sub(x,edge))),sign(evald(add(x,edge)))];
let u=ceil(v.mean,10n**12n),ll=floor(v.lower,10n**12n),vv=ceil(v.variance,10n**24n);if(String(u)!==arm.U12||String(ll)!==arm.L12||String(vv)!==arm.variance24)throw Error('ticks');
let gain=sub(base.mean,v.mean),drop=sub(Q(1),div(v.variance,base.variance)),allow=Q(-31518020995n,10n**10n);
out.push({mode:arm.mode,coefficient:fmt(x),stationaryBracket:bracket,score,U12:String(u),L12:String(ll),variance24:String(vv),gainTicks:ticks(gain,10n**15n),varianceDropTicks:ticks(drop,10n**12n),ownWidth:String(u-ll),combinedWidth:String(u-floor(allow,10n**12n)),lowerGainTicks:ticks(sub(v.lower,allow),10n**15n)})
}
let a=out[0].score,b=out[1].score,matchedGain=sub(from(a.mean),from(b.mean)),matchedVar=sub(Q(1),div(from(b.variance),from(a.variance)));
return {baseline:Object.fromEntries(Object.entries(base).map(([k,v])=>[k,fmt(v)])),arms:out,matchedGainTicks:ticks(matchedGain,10n**15n),matchedVarianceDropTicks:ticks(matchedVar,10n**12n)}
}
const fs=require('fs'),path=require('path');
const index=JSON.parse(fs.readFileSync(process.argv[2],'utf8')).filter(x=>x.name==='strong-gen17');
const old=JSON.parse(fs.readFileSync(process.argv[3],'utf8'))[0],author=JSON.parse(fs.readFileSync(process.argv[4],'utf8'));let q=[];
for(let x of index){const s=fs.readFileSync(path.join(process.argv[5],x.sha+'.json'),'utf8');if(sha1('blob '+s.length+'\0'+s)!==x.sha)throw Error('hash');let a=JSON.parse(s);if(a.length!==x.count||q.length!==x.start||a.some(v=>typeof v!=='string'||!(/^[1-9]\d*$/).test(v)))throw Error('input');q.push(...a)}
const b=run(q,old),o=scoreFixed(b,old,author);console.log(JSON.stringify({bank:b,result:o},null,2))
