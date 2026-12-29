// Node 20+; usage: node verify.js index.json moment-rows.json prior-rank2-rows.json witness-dir
const fs=require('fs'),crypto=require('crypto'),path=require('path');const notify=x=>console.error(JSON.stringify(x));
function run3(qs,old){
const st=Date.now(),B=2n*10n**12n,D=B/2n,G=1148912529310n,N=30,oldZ=BigInt(old.Z),oldH=BigInt(old.H),oldR=BigInt(old.R);
let q=qs.map(BigInt),z='\x00'.repeat(N),arr=[z],ix=new Map([[z,0]]),prev=0,levels=[1];
const guard=()=>{if(Date.now()-st>650000)throw Error('wall cap');if(arr.length>1600000)throw Error('retained cap')};
function ops(s){let n=s.charCodeAt(0),tail=s.slice(1);return [tail+s[0],s.at(-1)+s.slice(0,-1),String.fromCharCode(n+1)+tail,...(n?[String.fromCharCode(n-1)+tail]:[])]}
for(let g=1;g<=19;g++){let end=arr.length;for(let j=prev;j<end;j++){if((j&16383)===0)guard();for(let t of ops(arr[j]))if(!ix.has(t)){ix.set(t,arr.length);arr.push(t)}}prev=end;levels.push(arr.length)}
const n17=levels[17],n18=levels[18],n19=levels[19];if(n17!==361639||n18!==731008||n19!==1475571||q.length!==n17)throw Error('control census');
notify({levels,seconds:(Date.now()-st)/1000,memoryEstimateBytes:1100000000,exteriorStreaming:true});
let f=[1n];for(let i=1;i<=20;i++)f.push(f.at(-1)*BigInt(i));
function data(s){let n=0,p=1n;for(let j=0;j<N;j++){let k=s.charCodeAt(j);n+=k;if(k>=2)p*=f[k]}if(n>20||f[20]%p)throw Error('factorial');return[n,f[20]/p]}
const val=(a,s)=>{let j=ix.get(s);return j===undefined||j>=a.length?0n:a[j]};
function action(a,s,n,y){return D*BigInt(n)*val(a,s)-B*(val(a,y[0])+val(a,y[1]))-2n*G*(val(a,y[2])+BigInt(s.charCodeAt(0))*(y.length===4?val(a,y[3]):0n))}
let h=new Array(n18),hh=new Array(n19),Z=0n,H=0n,R=0n,leak=0n;
for(let j=0;j<n18;j++){if((j&16383)===0)guard();let s=arr[j],[n,w]=data(s),v=q[j]??0n,hj=action(q,s,n,ops(s));h[j]=hj;Z+=w*v*v;H+=w*v*hj;R+=w*hj*hj;if(j>=n17)leak+=w*hj*hj}
if(Z!==380n*oldZ||H!==380n*oldH||R!==380n*oldR||leak!==380n*BigInt(old.leak))throw Error('old moment failure');
notify({oldMatch:true,seconds:(Date.now()-st)/1000});
for(let j=0;j<n19;j++){if((j&16383)===0)guard();let s=arr[j],[n]=data(s);hh[j]=action(h,s,n,ops(s))}
let gram=Array.from({length:4},()=>Array(4).fill(0n)),exteriorGram=0n,newRows=0,attempts=0,duplicate=0;
function scoreRow(s,j){let[n,w]=data(s),y=ops(s),v=j===undefined?[0n,0n,0n,action(hh,s,n,y)]:[q[j]??0n,h[j]??0n,hh[j],action(hh,s,n,y)];for(let a=0;a<4;a++)if(v[a])for(let b=a;b<4;b++)if(v[b])gram[a][b]+=w*v[a]*v[b];if(j===undefined)exteriorGram+=w*v[3]*v[3]}
for(let j=0;j<n19;j++){if((j&16383)===0)guard();scoreRow(arr[j],j)}
// Every possible exterior neighbor is generated, but processed only for its
// lowest-index gen19 reverse parent. No gen20 map or full gen20 action stored.
for(let j=n18;j<n19;j++){if((j&16383)===0)guard();for(let t of new Set(ops(arr[j]))){if(ix.has(t))continue;attempts++;let min=Infinity;for(let s of ops(t)){let k=ix.get(s);if(k!==undefined&&k<min)min=k}if(min<n18||min===Infinity)throw Error('frontier');if(min!==j){duplicate++;continue}newRows++;if(newRows>1800000)throw Error('exterior count cap');scoreRow(t,undefined)}}
levels.push(n19+newRows);
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)gram[b][a]=gram[a][b];
let moments=[];for(let k=0;k<=6;k++){let v;for(let a=0;a<4;a++){let b=k-a;if(b<0||b>=4)continue;if(v!==undefined&&v!==gram[a][b])throw Error('Hankel discrepancy');v=gram[a][b]}moments.push(v)}
if(moments[0]!==Z||moments[1]!==H||moments[2]!==R||newRows+duplicate!==attempts)throw Error('cross controls');
return {levels,exteriorRows:newRows,exteriorAttempts:attempts,exteriorDuplicates:duplicate,exteriorH3Norm:String(exteriorGram),B:String(B),oldLeak:String(leak),gram:gram.map(r=>r.map(String)),moments:moments.map(String),seconds:(Date.now()-st)/1000}
}
function evaluate3(bank,prior){
const abs=a=>a<0n?-a:a,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},F=(n,d=1n)=>{if(!d)throw Error('den');if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]},add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),num=a=>{let p=abs(a[0]).toString(),q=a[1].toString(),l=Math.min(16,p.length),m=Math.min(16,q.length);return (a[0]<0n?-1:1)*Number(p.slice(0,l))/Number(q.slice(0,m))*10**(p.length-l-q.length+m)},fmt=a=>a.map(String),from=a=>a.map(BigInt),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],floor=(a,s)=>{let n=a[0]*s,d=a[1];return n>=0n?n/d:-((-n+d-1n)/d)},ceil=(a,s)=>-floor(neg(a),s),pow=(a,n)=>F(a[0]**BigInt(n),a[1]**BigInt(n));
const B=BigInt(bank.B),M=bank.moments.map(BigInt),m=M.map((v,k)=>F(v,M[0]*B**BigInt(k))),E=m[1],beta=F(-309n,100n),V=sub(m[2],sq(E)),mu3=add(sub(m[3],mul(F(3n),mul(E,m[2]))),mul(F(2n),pow(E,3))),c=div(mu3,V);
// q, (H-E)q, [(H-E)^2 - V - c(H-E)]q.
let pol=[[F(1n),F(0n),F(0n)],[neg(E),F(1n),F(0n)],[sub(add(sq(E),mul(c,E)),V),neg(add(mul(F(2n),E),c)),F(1n)]];
function moment(A,C,k){let s=F(0n);for(let i=0;i<3;i++)for(let j=0;j<3;j++)s=add(s,mul(mul(A[i],C[j]),m[i+j+k]));return s}
let n2=moment(pol[2],pol[2],0);if(V[0]<=0n||n2[0]<=0n)throw Error('rank');
let scales=[0, Math.round(-.5*Math.log2(num(V))),Math.round(-.5*Math.log2(num(n2)))];let dyadic=e=>e>=0?F(2n**BigInt(e)):F(1n,2n**BigInt(-e));
let p=pol.map((a,i)=>a.map(x=>mul(x,dyadic(scales[i]))));
let G=p.map(a=>p.map(b=>moment(a,b,0))),H=p.map(a=>p.map(b=>moment(a,b,1))),R=p.map(a=>p.map(b=>moment(a,b,2)));for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j&&G[i][j][0]!==0n)throw Error('orthogonal');
function score(a){let form=A=>{let s=F(0n);for(let i=0;i<3;i++)for(let j=0;j<3;j++)s=add(s,mul(mul(a[i],a[j]),A[i][j]));return s};let norm=form(G),mean=div(form(H),norm),variance=sub(div(form(R),norm),sq(mean)),pole=sub(beta,mean);if(norm[0]<=0n||variance[0]<0n||pole[0]<=0n)throw Error('physical guard');let lower=sub(mean,div(variance,pole));return{norm,mean,variance,lower}}
let raw=prior.arms[0],rawCoef=div(from(raw.coefficient),dyadic(scales[1])),rawScore=score([F(1n),rawCoef,F(0n)]);for(let key of ['mean','variance','lower','norm'])if(!eq(rawScore[key],from(raw.values[key])))throw Error('raw nested mismatch '+key);
let K=G.map((a,i)=>a.map((v,j)=>sub(mul(beta,v),H[i][j]))),N=H.map((a,i)=>a.map((v,j)=>sub(mul(beta,v),R[i][j]))),A=N.map((a,i)=>a.map((v,j)=>sub(v,mul(E,K[i][j]))));
// Exact cubic det(A-zK), z=L-E. Proposal only; score exact.
let poly=Array.from({length:4},()=>F(0n));let perms=[[0,1,2,1],[0,2,1,-1],[1,0,2,-1],[1,2,0,1],[2,0,1,1],[2,1,0,-1]];
for(let [i,j,k,s] of perms){let a=[F(BigInt(s))];for(let [u,v] of [[0,i],[1,j],[2,k]]){let t=Array.from({length:a.length+1},()=>F(0n));for(let l=0;l<a.length;l++){t[l]=add(t[l],mul(a[l],A[u][v]));t[l+1]=sub(t[l+1],mul(a[l],K[u][v]))}a=t}for(let l=0;l<4;l++)poly[l]=add(poly[l],a[l])}
let [d,c1,b,a]=poly.map(num),bb=b/a,cc=c1/a,dd=d/a,pp=cc-bb*bb/3,qq=2*bb**3/27-bb*cc/3+dd,disc=(qq/2)**2+(pp/3)**3;
let roots;if(disc>0)roots=[Math.cbrt(-qq/2+Math.sqrt(disc))+Math.cbrt(-qq/2-Math.sqrt(disc))-bb/3];else{let rad=2*Math.sqrt(-pp/3),arg=(3*qq/(2*pp))*Math.sqrt(-3/pp),th=Math.acos(Math.max(-1,Math.min(1,arg)))/3;roots=[0,1,2].map(k=>rad*Math.cos(th-2*Math.PI*k/3)-bb/3)}
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],norm=a=>a.reduce((s,x)=>s+x*x,0),form=(M,x)=>M.reduce((s,a,i)=>s+a.reduce((t,v,j)=>t+num(v)*x[i]*x[j],0),0);
let opts=[];for(let z of roots){if(!Number.isFinite(z))throw Error('root');let mat=A.map((r,i)=>r.map((v,j)=>num(v)-z*num(K[i][j]))),vec=[cross(mat[0],mat[1]),cross(mat[0],mat[2]),cross(mat[1],mat[2])].sort((a,b)=>norm(b)-norm(a))[0];if(!vec[0])continue;vec=vec.map(v=>v/vec[0]);let k=form(K,vec),t=form(N,vec)/k;if(k>0&&Number.isFinite(t))opts.push({z,vec,K:k,L:t})}
opts.sort((a,b)=>b.L-a.L);if(!opts.length)throw Error('no admissible root');let q=opts[0].vec.map(x=>F(BigInt(Math.round(x*2**40)),2n**40n)),row=score(q),out=Object.fromEntries(Object.entries(row).map(([k,v])=>[k,fmt(v)]));
return {moments:m.map(fmt),E:fmt(E),variance0:fmt(V),mu3:fmt(mu3),orthogonalC:fmt(c),scales,pol:p.map(r=>r.map(fmt)),G:G.map(r=>r.map(fmt)),H:H.map(r=>r.map(fmt)),R:R.map(r=>r.map(fmt)),rawReplay:Object.fromEntries(Object.entries(rawScore).map(([k,v])=>[k,fmt(v)])),characteristic:poly.map(fmt),roots,admissible:opts,coefficient:q.map(fmt),score:out,U12:String(ceil(row.mean,10n**12n)),L12:String(floor(row.lower,10n**12n)),variance24:String(ceil(row.variance,10n**24n)),mean:num(row.mean),lower:num(row.lower),variance:num(row.variance),varianceReductionRaw:1-num(div(row.variance,rawScore.variance)),energyGain:num(sub(from(prior.arms[1].values.mean),row.mean)),lowerGain:num(sub(row.lower,F(-31518020995n,10n**10n)))}
}
const index=JSON.parse(fs.readFileSync(process.argv[2],'utf8')).filter(x=>x.name==='strong-gen17'),old=JSON.parse(fs.readFileSync(process.argv[3],'utf8'))[0],prior=JSON.parse(fs.readFileSync(process.argv[4],'utf8'));let q=[];
for(const x of index){const bytes=fs.readFileSync(path.join(process.argv[5],x.sha+'.json'));const sha=crypto.createHash('sha1').update('blob '+bytes.length+'\x00').update(bytes).digest('hex');if(sha!==x.sha)throw Error('Git blob mismatch');const a=JSON.parse(bytes);if(a.length!==x.count||q.length!==x.start||a.some(v=>typeof v!=='string'||!/^[1-9][0-9]*$/.test(v)))throw Error('chunk shape');q.push(...a)}
const bank=run3(q,old),result=evaluate3(bank,prior);console.log(JSON.stringify({bank,result},null,2));
