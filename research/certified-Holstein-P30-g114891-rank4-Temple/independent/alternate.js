function sha1(s){const n=s.length,sz=Math.ceil((n+9)/64)*64,b=new Uint8Array(sz);for(let i=0;i<n;i++){let a=s.charCodeAt(i);if(a>127)throw Error('ASCII');b[i]=a}b[n]=128;let dv=new DataView(b.buffer);dv.setUint32(sz-4,n*8,false);let h=[0x67452301,0xefcdab89,0x98badcfe,0x10325476,0xc3d2e1f0],w=new Int32Array(80),rot=(x,n)=>(x<<n)|(x>>>(32-n));for(let o=0;o<sz;o+=64){for(let j=0;j<16;j++)w[j]=dv.getInt32(o+4*j,false);for(let j=16;j<80;j++)w[j]=rot(w[j-3]^w[j-8]^w[j-14]^w[j-16],1);let[a,c,d,e,f]=h;for(let j=0;j<80;j++){let k=j<20?0x5a827999:j<40?0x6ed9eba1:j<60?0x8f1bbcdc:0xca62c1d6,fn=j<20?(c&d)|(~c&e):j<40?c^d^e:j<60?(c&d)|(c&e)|(d&e):c^d^e;let t=(rot(a,5)+fn+f+k+w[j])|0;f=e;e=d;d=rot(c,30);c=a;a=t}for(let [i,v] of [a,c,d,e,f].entries())h[i]=(h[i]+v)|0}return h.map(x=>(x>>>0).toString(16).padStart(8,'0')).join('')}
function run4(qs,old,priorBank){
const st=Date.now(),D=10n**12n,B=2n*D,G=1148912529310n,cap=3100000,tableSize=2**23,mask=tableSize-1,words=6,W=(1<<25)-1,typedBytes=cap*words*4+tableSize*4,actionRows=361639+731008+1475571+2974902,memBound=typedBytes+actionRows*160+300000000;if(memBound>2*1024**3)throw Error('preflight');
let q=qs.map(BigInt),keys=new Uint32Array(cap*words),tab=new Uint32Array(tableSize),size=0,maxProbe=0,lookups=0;
const guard=()=>{if(Date.now()-st>580000||size>=cap)throw Error('cap')};
function find(t,ins=false){let h=0x9e3779b9;for(let a of t)h=Math.imul(h^a,0x85ebca6b);h^=h>>>13;h=Math.imul(h,0xc2b2ae35);h^=h>>>16;let p=h&mask,steps=0;lookups++;
while(tab[p]){let j=tab[p]-1,k=words*j,yes=true;for(let w=0;w<words;w++)if(keys[k+w]!==t[w]){yes=false;break}if(yes){maxProbe=Math.max(maxProbe,steps);return j}p=(p+1)&mask;if(++steps>1000)throw Error('probe')}
maxProbe=Math.max(maxProbe,steps);if(!ins)return-1;if(size>=cap)throw Error('cap');let j=size++;keys.set(t,words*j);tab[p]=j+1;return j}
const key=j=>Array.from(keys.subarray(words*j,words*(j+1)));
function nbr(t){let l=[],r=[];for(let i=0;i<words;i++){l.push((t[i]>>>5)|((t[(i+1)%words]&31)<<20));r.push(((t[i]<<5)&W)|(t[(i+words-1)%words]>>>20))}let u=t.slice(),d=t.slice();u[0]++;d[0]--;return t[0]&31?[l,r,u,d]:[l,r,u]}
find([0,0,0,0,0,0],true);let prev=0,levels=[1];
for(let g=1;g<=20;g++){let end=size;for(let j=prev;j<end;j++){if(!(j&16383))guard();for(let t of nbr(key(j)))find(t,true)}prev=end;levels.push(size);if(size!==priorBank.levels[g])throw Error('BFS level '+g)}
const n17=levels[17],n18=levels[18],n19=levels[19],n20=levels[20];if(q.length!==n17||n20!==2974902)throw Error('census');
let f=[1n];for(let i=1;i<=21;i++)f.push(f[i-1]*BigInt(i));
function data(t){let n=0,p=1n;for(let a of t){if(a>>>25)throw Error('word');for(let i=0;i<5;i++){let k=a&31;if(k>21)throw Error('digit');n+=k;p*=f[k];a>>>=5}}if(n>21||f[21]%p)throw Error('rank');return[n,f[21]/p]}
function ids(t){return nbr(t).map(x=>find(x))}
function scatter(a,len){let b=new Array(len).fill(0n);for(let j=0;j<a.length;j++){if(!(j&16383))guard();let t=key(j),[n]=data(t),o=BigInt(t[0]&31),v=a[j],[l,r,u,d]=ids(t);if(l<0||r<0||u<0||l>=len||r>=len||u>=len||(d!==undefined&&(d<0||d>=len)))throw Error('support');b[j]+=D*BigInt(n)*v;b[l]-=B*v;b[r]-=B*v;b[u]-=2n*G*(o+1n)*v;if(d!==undefined)b[d]-=2n*G*v}return b}
let h=scatter(q,n18),hh=scatter(h,n19),hhh=scatter(hh,n20);
let gram=Array.from({length:5},()=>Array(5).fill(0n)),leak=0n,ext3=0n,ext4=0n,exteriorRows=0,exteriorAttempts=0,exteriorDuplicates=0;
function val(a,j){return j===undefined||j<0||j>=a.length?0n:a[j]}
function fourth(t,j,n,y){let [l,r,u,d]=y;return D*BigInt(n)*val(hhh,j)-B*(val(hhh,l)+val(hhh,r))-2n*G*(val(hhh,u)+BigInt(t[0]&31)*val(hhh,d))}
for(let j=0;j<n20;j++){if(!(j&16383))guard();let t=key(j),[n,w]=data(t),v=[q[j]??0n,h[j]??0n,hh[j]??0n,hhh[j],fourth(t,j,n,ids(t))];for(let a=0;a<5;a++)if(v[a])for(let b=a;b<5;b++)if(v[b])gram[a][b]+=w*v[a]*v[b];if(j>=n17&&j<n18)leak+=w*v[1]*v[1];if(j>=n19)ext3+=w*v[3]*v[3]}
for(let a=0;a<4;a++)for(let b=a;b<4;b++)if(gram[a][b]!==21n*BigInt(priorBank.gram[a][b]))throw Error('old full Gram');if(ext3!==21n*BigInt(priorBank.exteriorH3Norm)||leak!==7980n*BigInt(old.leak))throw Error('old ext');
function equal(a,b){for(let i=0;i<words;i++)if(a[i]!==b[i])return false;return true}
function less(a,b){for(let i=0;i<words;i++){if(a[i]<b[i])return true;if(a[i]>b[i])return false}return false}
for(let j=n19;j<n20;j++){if(!(j&16383))guard();let p=key(j),seen=[];for(let t of nbr(p)){if(seen.some(a=>equal(a,t)))continue;seen.push(t);if(find(t)>=0)continue;exteriorAttempts++;let y=ids(t),best=null;for(let k of y){if(k<0)continue;if(k<n19)throw Error('older parent');let a=key(k);if(best===null||less(a,best))best=a}if(best===null)throw Error('orphan');if(!equal(best,p)){exteriorDuplicates++;continue}exteriorRows++;if(exteriorRows>3400000)throw Error('exterior cap');let [n,w]=data(t),v=fourth(t,-1,n,y);ext4+=w*v*v}}
gram[4][4]+=ext4;levels.push(n20+exteriorRows);
for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)gram[b][a]=gram[a][b];
let moments=[];for(let k=0;k<=8;k++){let v=null;for(let a=0;a<5;a++){let b=k-a;if(b<0||b>=5)continue;if(v!==null&&v!==gram[a][b])throw Error('Hankel');v=gram[a][b]}moments.push(v)}
if(exteriorRows+exteriorDuplicates!==exteriorAttempts||moments[0]!==7980n*BigInt(old.Z)||moments[1]!==7980n*BigInt(old.H)||moments[2]!==7980n*BigInt(old.R))throw Error('controls');
return {levels,typedBytes,memBound,maxProbe,lookups,exteriorRows,exteriorAttempts,exteriorDuplicates,exteriorH4Norm:String(ext4),B:String(B),oldLeak:String(leak),gram:gram.map(r=>r.map(String)),moments:moments.map(String),seconds:(Date.now()-st)/1000}
}
function score4(bank,prior,author){const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a},Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(!d)throw Error('zero');if(d<0n){n=-n;d=-d}let k=gcd(n,d);return[n/k,d/k]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),fmt=a=>a.map(String),from=a=>Q(BigInt(a[0]),BigInt(a[1])),cmp=(a,b)=>{let t=a[0]*b[1]-b[0]*a[1];return t<0n?-1:t>0n?1:0},floor=(a,s)=>{let n=a[0]*s,d=a[1];return n>=0n?n/d:-((-n+d-1n)/d)},ceil=(a,s)=>-floor(neg(a),s),ticks=(a,s)=>[String(floor(a,s)),String(ceil(a,s))];

const B=BigInt(bank.B),M=bank.moments.map(BigInt),m=M.map((v,k)=>Q(v,M[0]*B**BigInt(k))),E=m[1],beta=Q(-309,100);
const inner=(a,b,k=0)=>a.reduce((s,x,i)=>b.reduce((t,y,j)=>add(t,mul(mul(x,y),m[i+j+k])),s),Q(0));
let p=prior.pol.map(r=>[...r.map(from),Q(0)]),v=[Q(0),Q(0),Q(0),Q(1)];
for(let a of p){let x=div(inner(a,v),inner(a,a));v=v.map((z,i)=>sub(z,mul(x,a[i])))}
const dyadic=e=>e>=0?Q(2n**BigInt(e)):Q(1n,2n**BigInt(-e));
let s=dyadic(author.scale),n=mul(inner(v,v),sq(s));if(cmp(n,Q(1,2))<0||cmp(n,Q(2))>0)throw Error('scale');p.push(v.map(x=>mul(x,s)));
const G=p.map(a=>p.map(b=>inner(a,b))),H=p.map(a=>p.map(b=>inner(a,b,1))),R=p.map(a=>p.map(b=>inner(a,b,2)));
function compare(k,v){if(JSON.stringify(v)!==JSON.stringify(author[k]))throw Error(k)}
compare('moments',m.map(fmt));compare('pol',p.map(r=>r.map(fmt)));compare('G',G.map(r=>r.map(fmt)));compare('H',H.map(r=>r.map(fmt)));compare('R',R.map(r=>r.map(fmt)));
for(let i=0;i<4;i++)for(let j=0;j<4;j++){if(i===j){if(G[i][j][0]<=0n)throw Error('rank')}else if(G[i][j][0]!==0n)throw Error('orthogonal');if(i<3&&j<3)for(let [a,b]of [[G,prior.G],[H,prior.H],[R,prior.R]])if(JSON.stringify(fmt(a[i][j]))!==JSON.stringify(b[i][j]))throw Error('old matrix')}
const score=q=>{let form=A=>q.reduce((s,x,i)=>q.reduce((t,y,j)=>add(t,mul(mul(x,y),A[i][j])),s),Q(0));let norm=form(G),mean=div(form(H),norm),variance=sub(div(form(R),norm),sq(mean)),gap=sub(beta,mean);if(norm[0]<=0n||variance[0]<0n||gap[0]<=0n)throw Error('physical');return{norm,mean,variance,lower:sub(mean,div(variance,gap))}};
let old=score([...prior.coefficient.map(from),Q(0)]);compare('priorReplay',Object.fromEntries(Object.entries(old).map(([k,v])=>[k,fmt(v)])));
let K=G.map((a,i)=>a.map((v,j)=>sub(mul(beta,v),H[i][j]))),N=H.map((a,i)=>a.map((v,j)=>sub(mul(beta,v),R[i][j]))),A=N.map((a,i)=>a.map((v,j)=>sub(v,mul(E,K[i][j]))));
function det(X){if(X.length===1)return X[0][0];return X[0].reduce((t,x,i)=>add(t,mul(i%2?neg(x):x,det(X.slice(1).map(r=>r.filter((_,j)=>j!==i))))),Q(0))}
let y=z=>det(A.map((a,i)=>a.map((v,j)=>sub(v,mul(Q(z),K[i][j])))));
let d=y(0),p1=y(1),pm1=y(-1),p2=y(2),pm2=y(-2),e1=sub(div(add(p1,pm1),Q(2)),d),e2=sub(div(add(p2,pm2),Q(2)),d),c4=div(sub(e2,mul(Q(4),e1)),Q(12)),c2=sub(e1,c4),s1=div(sub(p1,pm1),Q(2)),s2=div(sub(p2,pm2),Q(4)),c3=div(sub(s2,s1),Q(3)),c1=sub(s1,c3),poly=[d,c1,c2,c3,c4];compare('characteristic',poly.map(fmt));
const deriv=a=>a.slice(1).map((x,i)=>mul(x,Q(i+1))),strip=a=>{while(a.length&&a.at(-1)[0]===0n)a.pop();return a};
function rem(a,b){let r=a.slice();while(r.length>=b.length){let j=r.length-b.length,k=div(r.at(-1),b.at(-1));for(let i=0;i<b.length;i++)r[i+j]=sub(r[i+j],mul(k,b[i]));strip(r)}return r}
let st=[poly,deriv(poly)];while(st.at(-1).length>1){let r=rem(st.at(-2),st.at(-1)).map(neg);if(!r.length)throw Error('multiple root');st.push(r)}
compare('sturm',st.map(a=>a.map(fmt)));let C=BigInt(author.rootBound);for(let i=0;i<4;i++){let r=div(poly[i],poly[4]);if(cmp(Q(C-1n),Q(abs(r[0]),r[1]))<=0)throw Error('root bound')}
const at=(p,x)=>p.reduceRight((a,b)=>add(mul(a,x),b),Q(0)),varn=x=>{let sg=st.map(p=>cmp(at(p,x),Q(0))).filter(x=>x!==0);return sg.slice(1).filter((v,i)=>v!==sg[i]).length};
let iv=author.intervals.map(r=>r.map(from));if(varn(Q(-C))-varn(Q(C))!==iv.length||iv.length!==4)throw Error('root count');
const I=x=>[x,x],ia=(a,b)=>[add(a[0],b[0]),add(a[1],b[1])],ineg=(a)=>[neg(a[1]),neg(a[0])],is=(a,b)=>ia(a,ineg(b)),im=(a,b)=>{let x=[mul(a[0],b[0]),mul(a[0],b[1]),mul(a[1],b[0]),mul(a[1],b[1])];x.sort(cmp);return[x[0],x[3]]};
function idet(X){if(X.length===1)return X[0][0];return X[0].reduce((t,x,i)=>ia(t,im(i%2?ineg(x):x,idet(X.slice(1).map(r=>r.filter((_,j)=>j!==i))))),I(Q(0)))}
let rootSigns=[];
for(let [l,h] of iv){if(varn(l)-varn(h)!==1||cmp(sub(h,l),Q(1,2n**42n))>0||at(poly,l)[0]===0n||at(poly,h)[0]===0n)throw Error('interval');
let Z=A.map((row,i)=>row.map((x,j)=>is(I(x),im([l,h],I(K[i][j])))));let sign=0,which=-1,val;
for(let i=0;i<4;i++){let co=Array.from({length:4},(_,j)=>{let t=idet(Z.filter((_,k)=>k!==i).map(row=>row.filter((_,k)=>k!==j)));return j%2?ineg(t):t});let z=co.reduce((s,x,i)=>co.reduce((t,y,j)=>ia(t,im(im(x,y),I(K[i][j]))),s),I(Q(0)));let q=cmp(z[0],Q(0))>0?1:cmp(z[1],Q(0))<0?-1:0;if(q){sign=q;which=i;val=z;break}}
if(!sign)throw Error('cofactor sign uncertain');rootSigns.push({interval:[fmt(l),fmt(h)],Ksign:sign,cofactorRow:which,KformTicks:[String(floor(val[0],10n**18n)),String(ceil(val[1],10n**18n))]})
}
if(rootSigns.filter(x=>x.Ksign===1).length!==1)throw Error('admissible');
let x=author.coefficient.map(from),vv=score(x);compare('score',Object.fromEntries(Object.entries(vv).map(([k,v])=>[k,fmt(v)])));
let U=ceil(vv.mean,10n**12n),L=floor(vv.lower,10n**12n),var24=ceil(vv.variance,10n**24n);compare('U12',String(U));compare('L12',String(L));compare('variance24',String(var24));
let gain=sub(old.mean,vv.mean),drop=sub(Q(1),div(vv.variance,old.variance)),allow=Q(-31518020995n,10n**10n),nominal=Q(-3151794355565601n,10n**15n);
return {coefficient:x.map(fmt),score:Object.fromEntries(Object.entries(vv).map(([k,v])=>[k,fmt(v)])),U12:String(U),L12:String(L),variance24:String(var24),gainTicks:ticks(gain,10n**15n),varianceDropTicks:ticks(drop,10n**12n),ownWidth:String(U-L),combinedWidth:String(U-floor(allow,10n**12n)),lowerGainTicks:ticks(sub(vv.lower,allow),10n**15n),nominalDeficitTicks:ticks(sub(vv.mean,nominal),10n**15n),rootSigns,allMatricesAndQuarticSturm:"exact"}
}
const fs=require('fs'),path=require('path');
const index=JSON.parse(fs.readFileSync(process.argv[2],'utf8')).filter(x=>x.name==='strong-gen17'),old=JSON.parse(fs.readFileSync(process.argv[3],'utf8'))[0],priorBank=JSON.parse(fs.readFileSync(process.argv[4],'utf8')),prior=JSON.parse(fs.readFileSync(process.argv[5],'utf8')),author=JSON.parse(fs.readFileSync(process.argv[6],'utf8'));let q=[];
for(let x of index){const s=fs.readFileSync(path.join(process.argv[7],x.sha+'.json'),'utf8');if(sha1('blob '+s.length+'\0'+s)!==x.sha)throw Error('hash');let a=JSON.parse(s);if(a.length!==x.count||q.length!==x.start||a.some(v=>typeof v!=='string'||!(/^[1-9]\d*$/).test(v)))throw Error('input');q.push(...a)}
let b=run4(q,old,priorBank),o=score4(b,prior,author);console.log(JSON.stringify({bank:b,result:o},null,2))
