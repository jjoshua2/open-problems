function cross(qs,old,priorBank){
const st=Date.now(),D=10n**12n,B=2n*D,G=1148912529310n,cap=1600000,tableSize=2**22,mask=tableSize-1,words=6,W=(1<<25)-1,typedBytes=cap*words*4+tableSize*4,actionRows=2*(88052+178616)+2*361639+2*731008+1475571,memBound=typedBytes+actionRows*160+300000000;if(memBound>2*1024**3)throw Error('preflight');
let Q=qs.map(a=>a.map(BigInt)),keys=new Uint32Array(cap*words),tab=new Uint32Array(tableSize),size=0,maxProbe=0,lookups=0;
const guard=()=>{if(Date.now()-st>580000||size>=cap)throw Error('cap')};
function find(t,ins=false){let h=0x9e3779b9;for(let a of t)h=Math.imul(h^a,0x85ebca6b);h^=h>>>13;h=Math.imul(h,0xc2b2ae35);h^=h>>>16;let p=h&mask,steps=0;lookups++;
while(tab[p]){let j=tab[p]-1,k=words*j,yes=true;for(let w=0;w<words;w++)if(keys[k+w]!==t[w]){yes=false;break}if(yes){maxProbe=Math.max(maxProbe,steps);return j}p=(p+1)&mask;if(++steps>1000)throw Error('probe')}
maxProbe=Math.max(maxProbe,steps);if(!ins)return-1;if(size>=cap)throw Error('cap');let j=size++;keys.set(t,words*j);tab[p]=j+1;return j}
const key=j=>Array.from(keys.subarray(words*j,words*(j+1)));
function nbr(t){let l=[],r=[];for(let i=0;i<words;i++){l.push((t[i]>>>5)|((t[(i+1)%words]&31)<<20));r.push(((t[i]<<5)&W)|(t[(i+words-1)%words]>>>20))}let u=t.slice(),d=t.slice();u[0]++;d[0]--;return t[0]&31?[l,r,u,d]:[l,r,u]}
find([0,0,0,0,0,0],true);let prev=0,levels=[1];
for(let g=1;g<=19;g++){let end=size;for(let j=prev;j<end;j++){if(!(j&16383))guard();for(let t of nbr(key(j)))find(t,true)}prev=end;levels.push(size);if(size!==priorBank.levels[g])throw Error('BFS level '+g)}
const n17=levels[17],n18=levels[18],n19=levels[19],n20=levels[19];if(Q[3].length!==n17||n20!==1475571)throw Error('census');
let f=[1n];for(let i=1;i<=21;i++)f.push(f[i-1]*BigInt(i));
function data(t){let n=0,p=1n;for(let a of t){if(a>>>25)throw Error('word');for(let i=0;i<5;i++){let k=a&31;if(k>21)throw Error('digit');n+=k;p*=f[k];a>>>=5}}if(n>21||f[21]%p)throw Error('rank');return[n,f[21]/p]}
function ids(t){return nbr(t).map(x=>find(x))}
function scatter(a,len,G){let b=new Array(len).fill(0n);for(let j=0;j<a.length;j++){if(!(j&16383))guard();let t=key(j),[n]=data(t),o=BigInt(t[0]&31),v=a[j],[l,r,u,d]=ids(t);if(l<0||r<0||u<0||l>=len||r>=len||u>=len||(d!==undefined&&(d<0||d>=len)))throw Error('support');b[j]+=D*BigInt(n)*v;b[l]-=B*v;b[r]-=B*v;b[u]-=2n*G*(o+1n)*v;if(d!==undefined)b[d]-=2n*G*v}return b}

let coupling=[574456264654n,812403840464n,994987437107n,1148912529310n],h=Q.map((a,i)=>scatter(a,i<2?levels[16]:n18,coupling[i])),hh=scatter(h[3],n19,coupling[3]);
function dot(a,b){let z=0n;for(let j=0;j<Math.min(a.length,b.length);j++){if(!(j&16383))guard();z+=data(key(j))[1]*a[j]*b[j]}return z}
let allMoments=Q.map((a,i)=>[dot(a,a),dot(a,h[i]),dot(h[i],h[i])]);let scale=[f[21]/f[16],f[21]/f[16],f[21]/f[18]];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(allMoments[i][j]!==BigInt(old[i][['Z','H','R'][j]])*scale[i])throw Error('old moments '+i);
for(let j=0;j<3;j++)if(allMoments[3][j]!==BigInt(priorBank.moments[j]))throw Error('D moments');
let plain=[dot(Q[0],Q[1]),dot(Q[1],Q[2])],strong=[0,2].map(i=>{let a=Q[i],ha=scatter(a,i<2?levels[16]:n18,coupling[3]);let v=[dot(a,Q[3]),dot(a,h[3]),dot(a,hh),dot(ha,hh)];if(v[1]!==dot(ha,Q[3])||v[2]!==dot(ha,h[3]))throw Error('Hermitian cross');return v});
return{levels,allMoments:allMoments.map(a=>a.map(String)),plainOverlap:plain.map(String),strongOverlap:strong.map(a=>a.map(String)),commonFactorial:String(f[21]),size,lookups,maxProbe,memBound,seconds:(Date.now()-st)/1000};
}
function score(bank,r4,prior4,peer4,old,six,donor,strong,author,src){
const T=1000000000000n,B=2000000000000n;
const abs=n=>n<0n?-n:n, gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a},f=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},get=a=>f(...a.map(BigInt)),add=(a,b)=>f(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),st=a=>a.map(String),floor=a=>a[0]>=0n?a[0]*T/a[1]:-((-a[0]*T+a[1]-1n)/a[1]),ceil=a=>-floor([-a[0],a[1]]),eq=(a,b)=>a[0]*b[1]===a[1]*b[0],test=(q,m)=>{if(!q)throw Error(m)},ck=(a,b,m)=>test(eq(a,get(b)),m),ticks=(a,b)=>[String(floor(a)),String(ceil(b))];
function root(a){test(a[0]>=0n&&a[1]>0n,'root');let q=a[0]*T*T,d=a[1],lo=0n,hi=T+1n;while(hi*hi*d<=q)hi*=2n;while(hi-lo>1n){let m=(lo+hi)>>1n;if(m*m*d<=q)lo=m;else hi=m;}return[f(lo,T),f(lo*lo*d===q?lo:hi,T)]}
let norms=[],mu=[],variance=[],eps=[],beta=[f(-2n),f(-9n,4n),f(-131n,50n),f(-309n,100n)],poly=new Array(4).fill(f(0n));
for(let i=0;i<3;i++){let [z,h,r]=bank.allMoments[i].map(BigInt);norms.push(f(z));mu.push(f(h,B*z));variance.push(f(r*z-h*h,B*B*z*z));test(eq(variance[i],f(BigInt(old[i].VN),BigInt(old[i].VD))),'old variance');}
for(let i=0;i<4;i++)for(let j=0;j<4;j++)poly[j]=add(poly[j],mul(get(r4.coefficient[i]),get(r4.pol[i][j])));
for(let j=0;j<4;j++){ck(poly[j],strong.poly[j],'prior strong poly');ck(poly[j],author.poly[j],'author poly');}
test(JSON.stringify(prior4.moments)===JSON.stringify(peer4.moments),'prior full independently replayed moments');
let M=peer4.moments.map(BigInt),mom=M.map((x,i)=>f(x,M[0]*B**BigInt(i)));
function form(k){let z=f(0n);for(let i=0;i<4;i++)for(let j=0;j<4;j++)z=add(z,mul(mul(poly[i],poly[j]),mom[i+j+k]));return z}
let norm=form(0);norms.push(mul(norm,f(M[0])));mu.push(div(form(1),norm));variance.push(sub(div(form(2),norm),sq(mu[3])));
ck(norm,r4.score.norm,'rank4 norm');ck(mu[3],r4.score.mean,'rank4 mean');ck(variance[3],r4.score.variance,'rank4 var');
for(let i=0;i<4;i++){let x=JSON.parse(src[i].content);test(x.n_sites===30&&x.params.N===1&&x.params.spinless&&x.boundary==='P'&&x.params.t===1&&x.params.w===.5&&x.params.g===[.574456264654,.812403840464,.994987437107,1.14891252931][i],'source');
ck(norms[i],author.norms[i],'norm');ck(mu[i],author.mean[i],'mu');ck(variance[i],author.variance[i],'variance');ck(beta[i],author.beta[i],'beta');
test(sub(beta[i],mu[i])[0]>0n,'pole');eps.push(root(div(variance[i],sq(sub(beta[i],mu[i]))))[1]);test(String(ceil(eps[i]))===author.epsTicks12[i],'epsilon');}
let v=[six.scalarRows[4].interval6[0],six.scalarRows[5].interval6[0],[donor.scalar.intervals[0].lower6,donor.scalar.intervals[0].upper6],strong.projectorTicks6[0]].map(x=>x.map(t=>f(BigInt(t),1000000n)));
for(let i=0;i<4;i++)for(let j=0;j<2;j++)ck(v[i][j],author.vacuum[i][j],'vacuum');
let overlaps=bank.plainOverlap.map(n=>f(BigInt(n)));
for(let i of [1,0]){let u=f(0n);for(let j=0;j<4;j++)u=add(u,mul(poly[j],f(BigInt(bank.strongOverlap[i][j]),B**BigInt(j))));overlaps.push(u);}
return [[0,1],[1,2],[2,3],[0,3]].map(([i,j],k)=>{let a=author.rows[k],O=overlaps[k],F=div(sq(O),mul(norms[i],norms[j])),d=root(sub(f(1n),F)),e=add(eps[i],eps[j]),lo=sub(d[0],e),hi=add(d[1],e);if(lo[0]<0n)lo=f(0n);if(hi[0]>hi[1])hi=f(1n);let f2=[sub(f(1n),sq(hi)),sub(f(1n),sq(lo))],h=[div(add(f(1n),lo),f(2n)),div(add(f(1n),hi),f(2n))],p=[sub(v[i][0],v[j][1]),sub(v[i][1],v[j][0])],vac=[div(add(f(1n),p[0]),f(2n)),div(add(f(1n),p[1]),f(2n))],gain=p.map(x=>div(x,f(2n))),ret=[div(p[0],hi),div(p[1],lo)];if(ret[1][0]>ret[1][1])ret[1]=f(1n);test(lo[0]>0n&&p[0][0]>0n,'positive');ck(O,a.overlap,'overlap');ck(F,a.trialF2,'f2');
let r={pair:[i,j],trialDTicks12:ticks(...d),trueDTicks12:ticks(lo,hi),trueF2Ticks12:ticks(...f2),HelstromTicks12:ticks(...h),vacuumReadoutTicks12:ticks(...vac),vacuumGainTicks12:ticks(...gain),retainedFractionTicks12:ticks(...ret),distanceGate:sub(lo,k===3?f(1n,5n):f(1n,20n))[0]>=0n,vacuumGate:k===3?sub(gain[0],f(1n,50n))[0]>=0n:null,positionReadout:'1/2'};
for(let key of Object.keys(r))test(JSON.stringify(r[key])===JSON.stringify(a[key]),'row '+k+' '+key);
return r});
}

if(typeof require==='function'&&require.main===module){
const fs=require('fs'),crypto=require('crypto'),path=require('path');
let [input,r4,prior4,peer4,six,donor,strong,author,raw,dir]=process.argv.slice(2),read=p=>JSON.parse(fs.readFileSync(p,'utf8')),x=read(input);let qs=x.indices.map(idx=>{let q=[];for(let c of idx){let b=fs.readFileSync(path.join(dir,c.sha+'.json'));if(crypto.createHash('sha1').update('blob '+b.length+'\x00').update(b).digest('hex')!==c.sha)throw Error('SHA');let v=JSON.parse(b);if(v.length!==c.count||q.length!==c.start)throw Error('shape');q.push(...v);}return q;});
let b=cross(qs,x.old,read(prior4));let rows=score(b,read(r4),read(prior4),read(peer4),x.old,read(six),read(donor),read(strong),read(author),read(raw));console.log(JSON.stringify({bank:b,rows},null,2));}
