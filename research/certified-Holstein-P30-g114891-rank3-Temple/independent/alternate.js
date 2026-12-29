function sha1(s){const n=s.length,sz=Math.ceil((n+9)/64)*64,b=new Uint8Array(sz);for(let i=0;i<n;i++){let a=s.charCodeAt(i);if(a>127)throw Error('ASCII');b[i]=a}b[n]=128;let dv=new DataView(b.buffer);dv.setUint32(sz-4,n*8,false);let h=[0x67452301,0xefcdab89,0x98badcfe,0x10325476,0xc3d2e1f0],w=new Int32Array(80),rot=(x,n)=>(x<<n)|(x>>>(32-n));for(let o=0;o<sz;o+=64){for(let j=0;j<16;j++)w[j]=dv.getInt32(o+4*j,false);for(let j=16;j<80;j++)w[j]=rot(w[j-3]^w[j-8]^w[j-14]^w[j-16],1);let[a,c,d,e,f]=h;for(let j=0;j<80;j++){let k=j<20?0x5a827999:j<40?0x6ed9eba1:j<60?0x8f1bbcdc:0xca62c1d6,fn=j<20?(c&d)|(~c&e):j<40?c^d^e:j<60?(c&d)|(c&e)|(d&e):c^d^e;let t=(rot(a,5)+fn+f+k+w[j])|0;f=e;e=d;d=rot(c,30);c=a;a=t}for(let [i,v] of [a,c,d,e,f].entries())h[i]=(h[i]+v)|0}return h.map(x=>(x>>>0).toString(16).padStart(8,'0')).join('')}
function run3(qs,old){
const D=10n**12n,B=2n*D,G=1148912529310n,N=30,t0=Date.now();
const q=qs.map(BigInt),vac="\0".repeat(N),arr=[vac],ix=new Map([[vac,0]]),levels=[1];let prev=0;
function nbr(s){let a=s.charCodeAt(0),rest=s.slice(1);return [rest+s[0],s.at(-1)+s.slice(0,-1),String.fromCharCode(a+1)+rest,a?String.fromCharCode(a-1)+rest:null]}
function guard(){if(Date.now()-t0>580000||arr.length>1600000)throw Error("cap")}
for(let i=1;i<=19;i++){let end=arr.length;for(let j=prev;j<end;j++){if(!(j&16383))guard();for(let s of nbr(arr[j]))if(s!==null&&!ix.has(s)){ix.set(s,arr.length);arr.push(s)}}prev=end;levels.push(arr.length)}
const n17=levels[17],n18=levels[18],n19=levels[19];if(n17!==361639||n18!==731008||n19!==1475571||q.length!==n17)throw Error('census');
let f=[1n];for(let i=1;i<=20;i++)f.push(f[i-1]*BigInt(i));const rank=new Uint8Array(n19),origin=new Uint8Array(n19);
for(let j=0;j<n19;j++){let s=arr[j],n=0;for(let i=0;i<N;i++)n+=s.charCodeAt(i);rank[j]=n;origin[j]=s.charCodeAt(0)}
function weight(s){let p=1n;for(let i=0;i<N;i++)p*=f[s.charCodeAt(i)];if(f[20]%p)throw Error('factorial');return f[20]/p}
function idx(s,len){let i=ix.get(s);if(i===undefined||i>=len)throw Error('forward support');return i}
function scatter(a,len){let b=new Array(len).fill(0n);for(let j=0;j<a.length;j++){if(!(j&16383))guard();let v=a[j],n=BigInt(rank[j]),o=BigInt(origin[j]),[l,r,u,d]=nbr(arr[j]);b[j]+=D*n*v;b[idx(l,len)]-=B*v;b[idx(r,len)]-=B*v;b[idx(u,len)]-=2n*G*(o+1n)*v;if(d!==null)b[idx(d,len)]-=2n*G*v}return b}
const h=scatter(q,n18),hh=scatter(h,n19);
let Z=0n,H=0n,R=0n,leak=0n;
for(let j=0;j<n18;j++){let w=weight(arr[j]),v=q[j]??0n,x=h[j];Z+=w*v*v;H+=w*v*x;R+=w*x*x;if(j>=n17)leak+=w*x*x}
if(Z!==380n*BigInt(old.Z)||H!==380n*BigInt(old.H)||R!==380n*BigInt(old.R)||leak!==380n*BigInt(old.leak))throw Error('old control');
let gram=Array.from({length:4},()=>Array(4).fill(0n)),exteriorGram=0n,attempts=0,duplicates=0,newRows=0;
function val(s){if(s===null)return 0n;let j=ix.get(s);return j===undefined?0n:hh[j]}
function third(s,j){let [l,r,u,d]=nbr(s),n=j===undefined?0n:BigInt(rank[j]),v=j===undefined?0n:hh[j];return D*n*v-B*(val(l)+val(r))-2n*G*(val(u)+BigInt(s.charCodeAt(0))*val(d))}
for(let j=0;j<n19;j++){if(!(j&16383))guard();let s=arr[j],w=weight(s),v=[q[j]??0n,h[j]??0n,hh[j],third(s,j)];for(let a=0;a<4;a++)if(v[a])for(let b=0;b<4;b++)if(v[b])gram[a][b]+=w*v[a]*v[b]}
for(let j=n18;j<n19;j++){if(!(j&16383))guard();let parent=arr[j];for(let t of new Set(nbr(parent))){if(t===null||ix.has(t))continue;attempts++;let min=null;for(let s of nbr(t)){if(s===null)continue;let k=ix.get(s);if(k===undefined)continue;if(k<n18)throw Error('not frontier');if(min===null||s<min)min=s}if(min===null)throw Error('orphan');if(min!==parent){duplicates++;continue}newRows++;if(newRows>1800000)throw Error('cap20');let v=third(t,undefined);exteriorGram+=weight(t)*v*v}}
gram[3][3]+=exteriorGram;levels.push(n19+newRows);let moments=[];
for(let k=0;k<=6;k++){let v=null;for(let i=0;i<4;i++){let j=k-i;if(j<0||j>=4)continue;if(v!==null&&v!==gram[i][j])throw Error('Hankel');v=gram[i][j]}moments.push(v)}
if(moments[0]!==Z||moments[1]!==H||moments[2]!==R||attempts!==newRows+duplicates)throw Error('control');
return {levels,exteriorRows:newRows,exteriorAttempts:attempts,exteriorDuplicates:duplicates,exteriorH3Norm:String(exteriorGram),B:String(B),oldLeak:String(leak),gram:gram.map(r=>r.map(String)),moments:moments.map(String),seconds:(Date.now()-t0)/1000}
}
function score3(bank,old,prior,author){const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a},Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let k=gcd(n,d);return[n/k,d/k]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),fmt=a=>a.map(String),from=a=>Q(BigInt(a[0]),BigInt(a[1])),cmp=(a,b)=>{let t=a[0]*b[1]-b[0]*a[1];return t<0n?-1:t>0n?1:0},floor=(a,s)=>{let n=a[0]*s,d=a[1];return n>=0n?n/d:-((-n+d-1n)/d)},ceil=(a,s)=>-floor(neg(a),s),ticks=(a,s)=>[String(floor(a,s)),String(ceil(a,s))];

const B=BigInt(bank.B),M=bank.moments.map(BigInt),m=M.map((v,k)=>Q(v,M[0]*B**BigInt(k))),E=m[1],beta=Q(-309,100);
const inner=(a,b,k=0)=>a.reduce((s,x,i)=>b.reduce((t,y,j)=>add(t,mul(mul(x,y),m[i+j+k])),s),Q(0));
const vec=(...xs)=>xs.map(x=>Q(x)),q=vec(1,0,0),hq=vec(0,1,0),hh=vec(0,0,1),vsub=(a,b,t)=>a.map((x,i)=>sub(x,mul(t,b[i])));
let u=vsub(hq,q,E),V=inner(u,u),w=vsub(vsub(hh,q,m[2]),u,div(inner(hh,u),V));
let p=[q,u,w],n2=inner(w,w),mu3=inner(u,u,1);mu3=sub(mu3,mul(E,V));let c=div(mu3,V);
let powers=author.scales,dyadic=e=>e>=0?Q(2n**BigInt(e)):Q(1n,2n**BigInt(-e));
for(let i=0;i<3;i++){let n=inner(p[i],p[i]),s=dyadic(powers[i]);if(cmp(mul(n,sq(s)),Q(1,2))<0||cmp(mul(n,sq(s)),Q(2))>0)throw Error('scale');p[i]=p[i].map(x=>mul(s,x))}
const G=p.map(a=>p.map(b=>inner(a,b))),H=p.map(a=>p.map(b=>inner(a,b,1))),R=p.map(a=>p.map(b=>inner(a,b,2)));
function compare(k,v){if(JSON.stringify(v)!==JSON.stringify(author[k]))throw Error(k)}
compare('moments',m.map(fmt));compare('E',fmt(E));compare('variance0',fmt(V));compare('mu3',fmt(mu3));compare('orthogonalC',fmt(c));compare('pol',p.map(r=>r.map(fmt)));compare('G',G.map(r=>r.map(fmt)));compare('H',H.map(r=>r.map(fmt)));compare('R',R.map(r=>r.map(fmt)));
for(let i=0;i<3;i++)for(let j=0;j<3;j++){if(i===j){if(G[i][j][0]<=0n)throw Error('rank')}else if(G[i][j][0]!==0n)throw Error('orthogonal')}
const score=q=>{let form=A=>q.reduce((s,x,i)=>q.reduce((t,y,j)=>add(t,mul(mul(x,y),A[i][j])),s),Q(0));let norm=form(G),mean=div(form(H),norm),variance=sub(div(form(R),norm),sq(mean)),gap=sub(beta,mean);if(norm[0]<=0n||variance[0]<0n||gap[0]<=0n)throw Error('physical');return{norm,mean,variance,lower:sub(mean,div(variance,gap))}};
let raw=score([Q(1),div(from(prior.arms[0].coefficient),dyadic(powers[1])),Q(0)]);for(let k of Object.keys(raw)){if(JSON.stringify(fmt(raw[k]))!==JSON.stringify(prior.arms[0].values[k]))throw Error('raw '+k)}compare('rawReplay',Object.fromEntries(Object.entries(raw).map(([k,v])=>[k,fmt(v)])));
let K=G.map((a,i)=>a.map((v,j)=>sub(mul(beta,v),H[i][j]))),N=H.map((a,i)=>a.map((v,j)=>sub(mul(beta,v),R[i][j]))),A=N.map((a,i)=>a.map((v,j)=>sub(v,mul(E,K[i][j]))));
function det(X){let t=Q(0);for(let i=0;i<3;i++){let j=(i+1)%3,k=(i+2)%3;t=add(t,mul(X[0][i],sub(mul(X[1][j],X[2][k]),mul(X[1][k],X[2][j]))))}return t}
const y=z=>det(A.map((a,i)=>a.map((v,j)=>sub(v,mul(Q(z),K[i][j])))));
let d=y(0),p1=y(1),p_1=y(-1),p2=y(2),b=sub(div(add(p1,p_1),Q(2)),d),s=div(sub(p1,p_1),Q(2)),a=div(sub(sub(sub(p2,d),mul(Q(4),b)),mul(Q(2),s)),Q(6)),cc=sub(s,a),poly=[d,cc,b,a];compare('characteristic',poly.map(fmt));
let x=author.coefficient.map(from),v=score(x);compare('score',Object.fromEntries(Object.entries(v).map(([k,v])=>[k,fmt(v)])));
let U=ceil(v.mean,10n**12n),L=floor(v.lower,10n**12n),var24=ceil(v.variance,10n**24n);compare('U12',String(U));compare('L12',String(L));compare('variance24',String(var24));
let gain=sub(from(prior.arms[1].values.mean),v.mean),drop=sub(Q(1),div(v.variance,raw.variance)),allow=Q(-31518020995n,10n**10n);
return {coefficient:x.map(fmt),score:Object.fromEntries(Object.entries(v).map(([k,v])=>[k,fmt(v)])),U12:String(U),L12:String(L),variance24:String(var24),gainTicks:ticks(gain,10n**15n),varianceDropTicks:ticks(drop,10n**12n),ownWidth:String(U-L),combinedWidth:String(U-floor(allow,10n**12n)),lowerGainTicks:ticks(sub(v.lower,allow),10n**15n),allMatricesAndCubic:"exact"}
}
const fs=require('fs'),path=require('path');
const index=JSON.parse(fs.readFileSync(process.argv[2],'utf8')).filter(x=>x.name==='strong-gen17'),old=JSON.parse(fs.readFileSync(process.argv[3],'utf8'))[0],prior=JSON.parse(fs.readFileSync(process.argv[4],'utf8')),author=JSON.parse(fs.readFileSync(process.argv[5],'utf8'));let q=[];
for(let x of index){const s=fs.readFileSync(path.join(process.argv[6],x.sha+'.json'),'utf8');if(sha1('blob '+s.length+'\0'+s)!==x.sha)throw Error('hash');let a=JSON.parse(s);if(a.length!==x.count||q.length!==x.start||a.some(v=>typeof v!=='string'||!(/^[1-9]\d*$/).test(v)))throw Error('input');q.push(...a)}
let b=run3(q,old),o=score3(b,old,prior,author);console.log(JSON.stringify({bank:b,result:o},null,2))
