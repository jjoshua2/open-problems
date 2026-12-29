// Node 20+; usage: node verify.js index.json old-moment-rows.json prior-rank3-bank.json prior-rank3-rows.json witness-dir
const fs=require('fs'),crypto=require('crypto'),path=require('path');const notify=x=>console.error(JSON.stringify(x));
function run4(qs,old,priorBank){
const st=Date.now(),B=2n*10n**12n,D=B/2n,G=1148912529310n,oldZ=BigInt(old.Z),oldH=BigInt(old.H),oldR=BigInt(old.R);
const cap=3100000,tableSize=2**23,mask=tableSize-1,typedBytes=cap*20+tableSize*4,actionRows=361639+731008+1475571+2974902,memBound=typedBytes+actionRows*160+300000000;
if(memBound>2*1024**3)throw Error('memory preflight');
let q=qs.map(BigInt),keys=new Uint32Array(cap*5),tab=new Uint32Array(tableSize),size=0,maxProbe=0,lookups=0;
const guard=()=>{if(Date.now()-st>650000)throw Error('wall cap');if(size>=cap)throw Error('retained cap')};
function find(t,insert=false){let[a,b,c,d,e]=t,h=0x811c9dc5;for(let v of t)h=Math.imul(h^v,0x01000193);h^=h>>>16;h=Math.imul(h,0x85ebca6b);h^=h>>>13;h=Math.imul(h,0xc2b2ae35);h^=h>>>16;let p=h&mask,steps=0;lookups++;
while(tab[p]){let j=tab[p]-1,k=5*j;if(keys[k]===a&&keys[k+1]===b&&keys[k+2]===c&&keys[k+3]===d&&keys[k+4]===e){maxProbe=Math.max(maxProbe,steps);return j}p=(p+1)&mask;if(++steps>1000)throw Error('hash probe cap')}
maxProbe=Math.max(maxProbe,steps);if(!insert)return -1;if(size>=cap)throw Error('map capacity');let j=size++,k=5*j;keys[k]=a;keys[k+1]=b;keys[k+2]=c;keys[k+3]=d;keys[k+4]=e;tab[p]=j+1;return j}
function key(j){let k=5*j;return[keys[k],keys[k+1],keys[k+2],keys[k+3],keys[k+4]]}
const W=(1<<30)-1;
function ops(t){let[a,b,c,d,e]=t,n=a&31;return[[(a>>>5)|((b&31)<<25),(b>>>5)|((c&31)<<25),(c>>>5)|((d&31)<<25),(d>>>5)|((e&31)<<25),(e>>>5)|(n<<25)],[(a<<5&W)|(e>>>25),(b<<5&W)|(a>>>25),(c<<5&W)|(b>>>25),(d<<5&W)|(c>>>25),(e<<5&W)|(d>>>25)],[a+1,b,c,d,e],...(n?[[a-1,b,c,d,e]]:[])]}
find([0,0,0,0,0],true);let prev=0,levels=[1];
for(let g=1;g<=20;g++){let end=size;for(let j=prev;j<end;j++){if((j&16383)===0)guard();for(let t of ops(key(j)))find(t,true)}prev=end;levels.push(size);if(levels[g]!==priorBank.levels[g])throw Error('prior census mismatch '+g)}
const n17=levels[17],n18=levels[18],n19=levels[19],n20=levels[20];if(q.length!==n17||n20!==2974902)throw Error('control census');
notify({levels,seconds:(Date.now()-st)/1000,typedBytes,memBound,maxProbe,lookups});
let f=[1n];for(let i=1;i<=21;i++)f.push(f.at(-1)*BigInt(i));
function data(t){let n=0,p=1n;for(let a of t)while(a){let k=a&31;n+=k;if(k>=2)p*=f[k];a>>>=5}if(n>21||f[21]%p)throw Error('factorial');return[n,f[21]/p]}
const val=(a,j)=>j<0||j>=a.length?0n:a[j];
function action(a,j,n,n0,y){return D*BigInt(n)*val(a,j)-B*(val(a,y[0])+val(a,y[1]))-2n*G*(val(a,y[2])+BigInt(n0)*(n0?val(a,y[3]):0n))}
function ids(t){return ops(t).map(x=>find(x))}
let h=new Array(n18),hh=new Array(n19),hhh=new Array(n20),Z=0n,H=0n,R=0n,leak=0n;
for(let j=0;j<n18;j++){if((j&16383)===0)guard();let t=key(j),[n,w]=data(t),v=q[j]??0n,hj=action(q,j,n,t[0]&31,ids(t));h[j]=hj;Z+=w*v*v;H+=w*v*hj;R+=w*hj*hj;if(j>=n17)leak+=w*hj*hj}
const fac=7980n;if(Z!==fac*oldZ||H!==fac*oldH||R!==fac*oldR||leak!==fac*BigInt(old.leak))throw Error('old controls');
for(let j=0;j<n19;j++){if((j&16383)===0)guard();let t=key(j),[n]=data(t);hh[j]=action(h,j,n,t[0]&31,ids(t))}
let g3=Array.from({length:4},()=>Array(4).fill(0n)),ext3=0n;
for(let j=0;j<n20;j++){if((j&16383)===0)guard();let t=key(j),[n,w]=data(t),v=action(hh,j,n,t[0]&31,ids(t));hhh[j]=v;let a=[q[j]??0n,h[j]??0n,hh[j]??0n,v];for(let k=0;k<4;k++)if(a[k])for(let l=k;l<4;l++)if(a[l])g3[k][l]+=w*a[k]*a[l];if(j>=n19)ext3+=w*v*v}
for(let a=0;a<4;a++)for(let b=a;b<4;b++)if(g3[a][b]!==21n*BigInt(priorBank.gram[a][b]))throw Error('prior full Gram');if(ext3!==21n*BigInt(priorBank.exteriorH3Norm))throw Error('prior exterior');
notify({priorRank3Exact:true,seconds:(Date.now()-st)/1000,maxProbe,lookups});
let gram=Array.from({length:5},()=>Array(5).fill(0n)),newRows=0,attempts=0,dup=0,ext4=0n;
for(let a=0;a<4;a++)for(let b=a;b<4;b++)gram[a][b]=g3[a][b];
function scoreRow(t,j,y){let[n,w]=data(t),v=action(hhh,j,n,t[0]&31,y);if(j<0){ext4+=w*v*v;gram[4][4]+=w*v*v;return}let a=[q[j]??0n,h[j]??0n,hh[j]??0n,hhh[j],v];for(let k=0;k<5;k++)if(a[k]&&v)gram[k][4]+=w*a[k]*v}
for(let j=0;j<n20;j++){if((j&16383)===0)guard();let t=key(j);scoreRow(t,j,ids(t))}
for(let j=n19;j<n20;j++){if((j&16383)===0)guard();let seen=[];for(let t of ops(key(j))){if(seen.some(s=>s.every((v,k)=>v===t[k])))continue;seen.push(t);if(find(t)>=0)continue;attempts++;let y=ids(t),min=Infinity;for(let k of y)if(k>=0&&k<min)min=k;if(min<n19||min===Infinity)throw Error('frontier');if(min!==j){dup++;continue}newRows++;if(newRows>3400000)throw Error('exterior cap');scoreRow(t,-1,y)}}
levels.push(n20+newRows);
for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)gram[b][a]=gram[a][b];
let moments=[];for(let k=0;k<=8;k++){let v;for(let a=0;a<5;a++){let b=k-a;if(b<0||b>=5)continue;if(v!==undefined&&v!==gram[a][b])throw Error('Hankel');v=gram[a][b]}moments.push(v)}
if(newRows+dup!==attempts||moments[0]!==Z||moments[1]!==H||moments[2]!==R)throw Error('controls');
return{levels,typedBytes,memBound,maxProbe,lookups,exteriorRows:newRows,exteriorAttempts:attempts,exteriorDuplicates:dup,exteriorH4Norm:String(ext4),B:String(B),oldLeak:String(leak),gram:gram.map(r=>r.map(String)),moments:moments.map(String),seconds:(Date.now()-st)/1000}
}
function evaluate4(bank,prior){
const abs=a=>a<0n?-a:a,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},F=(n,d=1n)=>{if(!d)throw Error('den');if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]},add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),num=a=>{let p=abs(a[0]).toString(),q=a[1].toString(),l=Math.min(16,p.length),m=Math.min(16,q.length);return (a[0]<0n?-1:1)*Number(p.slice(0,l))/Number(q.slice(0,m))*10**(p.length-l-q.length+m)},fmt=a=>a.map(String),from=a=>a.map(BigInt),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],floor=(a,s)=>{let n=a[0]*s,d=a[1];return n>=0n?n/d:-((-n+d-1n)/d)},ceil=(a,s)=>-floor(neg(a),s),pow=(a,n)=>F(a[0]**BigInt(n),a[1]**BigInt(n));
const B=BigInt(bank.B),M=bank.moments.map(BigInt),m=M.map((v,k)=>F(v,M[0]*B**BigInt(k))),E=m[1],beta=F(-309n,100n);
for(let k=0;k<7;k++)if(!eq(m[k],from(prior.moments[k])))throw Error('prior normalized moments');
let p=prior.pol.map(r=>[...r.map(from),F(0n)]);
function moment(A,C,k){let s=F(0n);for(let i=0;i<4;i++)for(let j=0;j<4;j++)s=add(s,mul(mul(A[i],C[j]),m[i+j+k]));return s}
let cubic=[neg(pow(E,3)),mul(F(3n),sq(E)),neg(mul(F(3n),E)),F(1n)];
for(const a of p){let x=div(moment(a,cubic,0),moment(a,a,0));cubic=cubic.map((v,k)=>sub(v,mul(x,a[k])))}
let n3=moment(cubic,cubic,0);if(n3[0]<=0n)throw Error('rank');let scale=Math.round(-.5*Math.log2(num(n3))),dyadic=e=>e>=0?F(2n**BigInt(e)):F(1n,2n**BigInt(-e));p.push(cubic.map(v=>mul(v,dyadic(scale))));
let G=p.map(a=>p.map(b=>moment(a,b,0))),H=p.map(a=>p.map(b=>moment(a,b,1))),R=p.map(a=>p.map(b=>moment(a,b,2)));
for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j&&G[i][j][0]!==0n)throw Error('orthogonal');
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(const [a,b] of [[G,prior.G],[H,prior.H],[R,prior.R]])if(!eq(a[i][j],from(b[i][j])))throw Error('prior matrix mismatch');
function score(a){let form=A=>{let s=F(0n);for(let i=0;i<4;i++)for(let j=0;j<4;j++)s=add(s,mul(mul(a[i],a[j]),A[i][j]));return s};let norm=form(G),mean=div(form(H),norm),variance=sub(div(form(R),norm),sq(mean)),pole=sub(beta,mean);if(norm[0]<=0n||variance[0]<0n||pole[0]<=0n)throw Error('physical guard');let lower=sub(mean,div(variance,pole));return{norm,mean,variance,lower}}
let oldScore=score([...prior.coefficient.map(from),F(0n)]);for(let key of ['mean','variance','lower','norm'])if(!eq(oldScore[key],from(prior.score[key])))throw Error('prior full score mismatch '+key);
let K=G.map((a,i)=>a.map((v,j)=>sub(mul(beta,v),H[i][j]))),N=H.map((a,i)=>a.map((v,j)=>sub(mul(beta,v),R[i][j]))),A=N.map((a,i)=>a.map((v,j)=>sub(v,mul(E,K[i][j]))));
let poly=Array.from({length:5},()=>F(0n));function perms(a){if(!a.length)return[[]];return a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(r=>[v,...r]))}
for(let perm of perms([0,1,2,3])){let parity=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(perm[i]>perm[j])parity++;let a=[F(parity%2?-1n:1n)];for(let u=0;u<4;u++){let v=perm[u],t=Array.from({length:a.length+1},()=>F(0n));for(let l=0;l<a.length;l++){t[l]=add(t[l],mul(a[l],A[u][v]));t[l+1]=sub(t[l+1],mul(a[l],K[u][v]))}a=t}for(let l=0;l<5;l++)poly[l]=add(poly[l],a[l])}
// Exact rational Sturm isolation of all stationary algebraic roots; proposal only.
// Isolating interval width <=2^-42, no direct energy/parameter grid.
const trim=a=>{while(a.length&&a.at(-1)[0]===0n)a.pop();return a},deriv=a=>a.slice(1).map((v,i)=>mul(v,F(BigInt(i+1)))),rem=(a,b)=>{a=a.slice();while(a.length>=b.length){let c=div(a.at(-1),b.at(-1)),s=a.length-b.length;for(let i=0;i<b.length;i++)a[i+s]=sub(a[i+s],mul(c,b[i]));trim(a)}return a},at=(a,x)=>{let s=F(0n);for(let i=a.length-1;i>=0;i--)s=add(mul(s,x),a[i]);return s};
let sturm=[poly,deriv(poly)];while(sturm.at(-1).length>1){let r=rem(sturm.at(-2),sturm.at(-1)).map(neg);if(!r.length)throw Error('multiple stationary root');sturm.push(r)}
function variations(x){let signs=sturm.map(p=>at(p,x)[0]).filter(v=>v!==0n).map(v=>v>0n?1:-1),n=0;for(let i=1;i<signs.length;i++)if(signs[i]!==signs[i-1])n++;return n}
let bound=2n;for(let i=0;i<4;i++){let v=div(poly[i],poly[4]);v=F(abs(v[0]),v[1]);let b=ceil(v,1n)+2n;if(b>bound)bound=b}
let lo=F(-bound),hi=F(bound),intervals=[],calls=0;
function isolate(l,h,vl,vh){if(++calls>10000)throw Error('Sturm cap');let count=vl-vh;if(!count)return;if(count<0)throw Error('Sturm sign');let width=sub(h,l);if(count===1&&width[0]*2n**42n<=width[1]){intervals.push([l,h]);return}let mid=div(add(l,h),F(2n));let vm=variations(mid);isolate(l,mid,vl,vm);isolate(mid,h,vm,vh)}
isolate(lo,hi,variations(lo),variations(hi));let roots=intervals.map(([l,h])=>num(div(add(l,h),F(2n))));
const det3=a=>a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]),norm=a=>a.reduce((s,x)=>s+x*x,0),form=(M,x)=>M.reduce((s,a,i)=>s+a.reduce((t,v,j)=>t+num(v)*x[i]*x[j],0),0);
let opts=[];for(let z of roots){let mat=A.map((r,i)=>r.map((v,j)=>num(v)-z*num(K[i][j]))),vecs=[];for(let i=0;i<4;i++){let vec=[];for(let j=0;j<4;j++)vec.push((j%2?-1:1)*det3(mat.filter((_,k)=>k!==i).map(r=>r.filter((_,k)=>k!==j))));vecs.push(vec)}
let vec=vecs.sort((a,b)=>norm(b)-norm(a))[0];if(!vec[0])continue;vec=vec.map(v=>v/vec[0]);let k=form(K,vec),t=form(N,vec)/k;if(k>0&&Number.isFinite(t))opts.push({z,vec,K:k,L:t})}
opts.sort((a,b)=>b.L-a.L);if(!opts.length)throw Error('no admissible stationary');let q=opts[0].vec.map(x=>F(BigInt(Math.round(x*2**40)),2n**40n)),row=score(q),out=Object.fromEntries(Object.entries(row).map(([k,v])=>[k,fmt(v)]));
return{moments:m.map(fmt),scale,pol:p.map(r=>r.map(fmt)),G:G.map(r=>r.map(fmt)),H:H.map(r=>r.map(fmt)),R:R.map(r=>r.map(fmt)),priorReplay:Object.fromEntries(Object.entries(oldScore).map(([k,v])=>[k,fmt(v)])),characteristic:poly.map(fmt),sturm:sturm.map(r=>r.map(fmt)),rootBound:String(bound),intervals:intervals.map(r=>r.map(fmt)),sturmCalls:calls,roots,admissible:opts,coefficient:q.map(fmt),score:out,U12:String(ceil(row.mean,10n**12n)),L12:String(floor(row.lower,10n**12n)),variance24:String(ceil(row.variance,10n**24n)),mean:num(row.mean),lower:num(row.lower),variance:num(row.variance),varianceReduction:1-num(div(row.variance,oldScore.variance)),energyGain:num(sub(oldScore.mean,row.mean)),lowerGain:num(sub(row.lower,F(-31518020995n,10n**10n)))}
}
const index=JSON.parse(fs.readFileSync(process.argv[2],'utf8')).filter(x=>x.name==='strong-gen17'),old=JSON.parse(fs.readFileSync(process.argv[3],'utf8'))[0],priorBank=JSON.parse(fs.readFileSync(process.argv[4],'utf8')),prior=JSON.parse(fs.readFileSync(process.argv[5],'utf8'));let q=[];
for(const x of index){const bytes=fs.readFileSync(path.join(process.argv[6],x.sha+'.json'));const sha=crypto.createHash('sha1').update('blob '+bytes.length+'\x00').update(bytes).digest('hex');if(sha!==x.sha)throw Error('Git blob mismatch');const a=JSON.parse(bytes);if(a.length!==x.count||q.length!==x.start||a.some(v=>typeof v!=='string'||!/^[1-9][0-9]*$/.test(v)))throw Error('chunk shape');q.push(...a)}
const bank=run4(q,old,priorBank),result=evaluate4(bank,prior);console.log(JSON.stringify({bank,result},null,2));
