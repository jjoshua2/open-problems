function sha1(s){const n=s.length,sz=Math.ceil((n+9)/64)*64,b=new Uint8Array(sz);for(let i=0;i<n;i++){let a=s.charCodeAt(i);if(a>127)throw Error('ASCII');b[i]=a}b[n]=128;let dv=new DataView(b.buffer);dv.setUint32(sz-4,n*8,false);let h=[0x67452301,0xefcdab89,0x98badcfe,0x10325476,0xc3d2e1f0],w=new Int32Array(80),rot=(x,n)=>(x<<n)|(x>>>(32-n));for(let o=0;o<sz;o+=64){for(let j=0;j<16;j++)w[j]=dv.getInt32(o+4*j,false);for(let j=16;j<80;j++)w[j]=rot(w[j-3]^w[j-8]^w[j-14]^w[j-16],1);let[a,c,d,e,f]=h;for(let j=0;j<80;j++){let k=j<20?0x5a827999:j<40?0x6ed9eba1:j<60?0x8f1bbcdc:0xca62c1d6,fn=j<20?(c&d)|(~c&e):j<40?c^d^e:j<60?(c&d)|(c&e)|(d&e):c^d^e;let t=(rot(a,5)+fn+f+k+w[j])|0;f=e;e=d;d=rot(c,30);c=a;a=t}for(let [i,v] of [a,c,d,e,f].entries())h[i]=(h[i]+v)|0}return h.map(x=>(x>>>0).toString(16).padStart(8,'0')).join('')}
function auditGap(bank,rows,original,source,expected){const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a},Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let k=gcd(n,d);return[n/k,d/k]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),fmt=a=>a.map(String),from=a=>Q(BigInt(a[0]),BigInt(a[1])),cmp=(a,b)=>{let t=a[0]*b[1]-b[0]*a[1];return t<0n?-1:t>0n?1:0},floor=(a,s)=>{let n=a[0]*s,d=a[1];return n>=0n?n/d:-((-n+d-1n)/d)},ceil=(a,s)=>-floor(neg(a),s),ticks=(a,s)=>[String(floor(a,s)),String(ceil(a,s))];

const B=BigInt(bank.B),D=B/2n,G=1148912529310n,N=30,M=bank.moments.map(BigInt),m=M.map((v,k)=>Q(v,M[0]*B**BigInt(k))),beta=Q(-309,100),U=Q(-3151794180920n,10n**12n);
const eq=(a,b)=>cmp(a,b)===0;
if(source.instance_id!=='Holstein/chain_30_P_f1_w0.5_g1.14891'||source.n_sites!==30||source.boundary!=='P'||source.params.t!==1||source.params.w!==.5||source.params.g!==1.14891252931||source.params.N!==1||!source.params.spinless)throw Error('source');
for(let k=0;k<9;k++)if(!eq(m[k],from(rows.moments[k])))throw Error('moment');
let poly=Array.from({length:4},(_,j)=>rows.coefficient.reduce((s,x,i)=>add(s,mul(from(x),from(rows.pol[i][j]))),Q(0)));
let form=k=>poly.reduce((s,x,i)=>poly.reduce((t,y,j)=>add(t,mul(mul(x,y),m[i+j+k])),s),Q(0));
let norm=form(0),mean=div(form(1),norm),variance=sub(div(form(2),norm),sq(mean));
for(let [k,v] of Object.entries({norm,mean,variance}))if(!eq(v,from(rows.score[k])))throw Error(k);
if(norm[0]<=0n||variance[0]<0n||cmp(mean,U)>0||cmp(U,beta)>=0)throw Error('score');
const vac="0".repeat(N),s1=x=>vac.slice(0,x)+"1"+vac.slice(x+1),arr=[vac],ix=new Map([[vac,0]]),levels=[1];let prev=0;
function nbr(s){let a=Number(s[0]),rest=s.slice(1);return [rest+s[0],s.at(-1)+s.slice(0,-1),String(a+1)+rest,a?String(a-1)+rest:null]}
for(let g=1;g<=5;g++){let end=arr.length;for(let j=prev;j<end;j++)for(let t of nbr(arr[j]))if(t!==null&&!ix.has(t)){ix.set(t,arr.length);arr.push(t)}prev=end;levels.push(arr.length);if(levels[g]!==bank.levels[g])throw Error('order')}
let powers=[original.slice(0,levels[5]).map(BigInt)];
// Forward scatter from larger exact neighborhood to next smaller. Every reverse source of a level<=r target lies within level r+1.
function scatter(a,cap){let b=Array(cap).fill(0n),acc=(s,v)=>{if(s===null)return;let j=ix.get(s);if(j!==undefined&&j<cap)b[j]+=v};for(let j=0;j<a.length;j++){let s=arr[j],n=0;for(let c of s)n+=Number(c);let o=BigInt(s[0]),v=a[j],[l,r,u,d]=nbr(s);acc(s,D*BigInt(n)*v);acc(l,-B*v);acc(r,-B*v);acc(u,-2n*G*(o+1n)*v);acc(d,-2n*G*v)}return b}
for(let k=1;k<=3;k++)powers.push(scatter(powers[k-1],levels[5-k]));
let fact=1n;for(let i=1n;i<=21n;i++)fact*=i;
let normFull=mul(Q(M[0]),norm),targets=[vac,s1(0),s1(29),s1(1)],names=['vacuum','origin','adjacent-1','adjacent+1'];
let events=targets.map((t,i)=>{let j=ix.get(t),h=powers.map(a=>a[j]);if(h.some(x=>x===undefined))throw Error('local');let amp=h.reduce((s,x,k)=>add(s,mul(poly[k],Q(x,B**BigInt(k)))),Q(0));let p=div(mul(Q(fact),sq(amp)),normFull);return{name:names[i],index:j,h:h.map(String),amplitude:fmt(amp),p:fmt(p)}});
let p=events.map(x=>from(x.p)),trial=[p[0],p[1],add(p[2],p[3]),p.reduce(add,Q(0))];
let S=10n**9n,e2=div(variance,sq(sub(beta,mean))),e2U=div(variance,sq(sub(beta,U)));
function sqrtUp(a){let l=0n,h=S+1n;while(h-l>1n){let x=(h+l)>>1n;if(x*x*a[1]>=a[0]*S*S)h=x;else l=x}return h}
let dt=sqrtUp(e2),dtU=sqrtUp(e2U),dist=Q(dt,S),pv=Q(floor(sub(trial[0],dist),S),S);
let max=(a,b)=>cmp(a,b)>=0?a:b,min=(a,b)=>cmp(a,b)<=0?a:b;
let prob=trial.map(v=>[String(floor(max(Q(0),sub(v,dist)),10n**6n)),String(ceil(min(Q(1),add(v,dist)),10n**6n))]);
function atan(b,k){let r=Q(0);for(let i=0;i<k;i++)r=add(r,Q(i%2?-1:1,BigInt(2*i+1)*BigInt(b)**BigInt(2*i+1)));return r}
let piLo=sub(mul(Q(16),atan(5,10)),mul(Q(4),atan(239,11)));if(cmp(piLo,Q(314159,100000))<=0)throw Error('pi');
let x=Q(2n*314159n,30n*100000n),c=Q(floor(sub(sq(x),div(sq(sq(x)),Q(12))),S),S),delta=sub(beta,U);
function test(k){let s=Q(k,S),tr=sub(add(delta,c),mul(Q(2),s)),det=add(sub(mul(mul(delta,c),pv),mul(s,add(delta,c))),sq(s));return{yes:tr[0]>0n&&det[0]>0n&&cmp(s,delta)<=0,trace:fmt(tr),det:fmt(det)}}
let k=BigInt(expected.gapTicks9),positive=test(k),next=test(k+1n);if(!positive.yes||next.yes)throw Error('gap');
let out={source:source.instance_id,levels,poly:poly.map(fmt),norm:fmt(norm),normFull:fmt(normFull),mean:fmt(mean),variance:fmt(variance),beta:fmt(beta),U:fmt(U),events,trial:trial.map(fmt),traceError2:fmt(e2),traceErrorTicks9:String(dt),traceErrorUTicks9:String(dtU),projectorTicks6:prob,vacuumForGap:fmt(pv),piLo:fmt(piLo),c:fmt(c),delta:fmt(delta),gapTicks9:String(k),positive,next};
for(let k of Object.keys(out))if(JSON.stringify(out[k])!==JSON.stringify(expected[k]))throw Error('mismatch '+k);
return out
}
const fs=require('fs');
function read(p,sha){let s=fs.readFileSync(p,'utf8');if(sha1('blob '+s.length+'\0'+s)!==sha)throw Error('Git SHA');return JSON.parse(s)}
const a=process.argv.slice(2);console.log(JSON.stringify(auditGap(read(a[0],'5bef2724206179288949d4d0f6f49d2cc710bafb'),read(a[1],'1e2dfb90b306f4d79fa11b4887fad12076351e49'),read(a[2],'bedb1c02bb6396a0e46348af3fb35dc4f205538c'),read(a[3],'7816e231157ea649fe18a39f3fac58b1f0410129'),read(a[4],'8633fb92ce501ac277519eb3e0634e14bae9e4b4')),null,2))
