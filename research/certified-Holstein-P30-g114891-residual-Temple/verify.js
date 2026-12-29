// Node 20+; usage: node verify.js index.json moment-rows.json witness-dir
// Witness files named <sha>.json (literal archived Git blob bytes).
const fs=require('fs'),crypto=require('crypto'),path=require('path');
const notify=x=>console.error(JSON.stringify(x));
function run(qs,old){
const st=Date.now(),D=10n**12n,B=2n*D,G=1148912529310n,N=30,oldZ=BigInt(old.Z),oldH=BigInt(old.H),oldR=BigInt(old.R);
const guard=()=>{if(Date.now()-st>650000)throw Error('time cap');if(arr.length>1600000)throw Error('structural cap')};
let q=qs.map(BigInt), z='\x00'.repeat(N),arr=[z],ix=new Map([[z,0]]),prev=0,levels=[1];
function ops(s){let n=s.charCodeAt(0),tail=s.slice(1);return [tail+s[0],s.at(-1)+s.slice(0,-1),String.fromCharCode(n+1)+tail,...(n?[String.fromCharCode(n-1)+tail]:[])]}
for(let g=1;g<=19;g++){let end=arr.length;for(let j=prev;j<end;j++){if((j&16383)===0)guard();for(let t of ops(arr[j]))if(!ix.has(t)){ix.set(t,arr.length);arr.push(t)}}prev=end;levels.push(arr.length)}
if(levels[17]!==361639||levels[18]!==731008||q.length!==levels[17])throw Error('old census');
const n19=arr.length,n18=levels[18],n17=levels[17];notify({levels,elapsed:(Date.now()-st)/1000,structural_memory_estimate_bytes:800000000});
const f=[1n];for(let i=1;i<=19;i++)f.push(f.at(-1)*BigInt(i));
function data(s){let n=0,p=1n;for(let j=0;j<N;j++){let k=s.charCodeAt(j);n+=k;if(k>=2)p*=f[k]}if(f[19]%p)throw Error('factorial');return[n,f[19]/p]}
const val=(a,s)=>{let i=ix.get(s);return (i===undefined||i>=a.length)?0n:a[i]};
let h=new Array(n18),d=new Array(n18),Z=0n,H=0n,R=0n,leak=0n;
for(let j=0;j<n18;j++){if((j&16383)===0)guard();let s=arr[j],n0=BigInt(s.charCodeAt(0)),[n,w]=data(s),y=ops(s),v=q[j]??0n;
let hj=D*BigInt(n)*v-B*(val(q,y[0])+val(q,y[1]))-2n*G*(val(q,y[2])+n0*(y.length===4?val(q,y[3]):0n));
h[j]=hj;d[j]=oldZ*hj-oldH*v;Z+=w*v*v;H+=w*v*hj;R+=w*hj*hj;if(j>=n17)leak+=w*hj*hj}
if(Z!==19n*oldZ||H!==19n*oldH||R!==19n*oldR||leak!==19n*BigInt(old.leak))throw Error('old moments fail');
notify({old_control:'exact match x19 factorial',seconds:(Date.now()-st)/1000});
const K=20,M=()=>Array.from({length:K},()=>Array(K).fill(0n)),gm=M(),hm=M(),rm=M();gm[0][0]=Z;hm[0][0]=H;rm[0][0]=R;
let active=0,exterior=0;
for(let j=0;j<n19;j++){if((j&16383)===0)guard();let s=arr[j],n0=BigInt(s.charCodeAt(0)),[n,w]=data(s),y=ops(s),v=q[j]??0n,hj=h[j]??0n,dj=d[j]??0n,i=n+1;
if(dj){gm[0][i]+=w*v*dj;gm[i][i]+=w*dj*dj;hm[0][i]+=w*hj*dj}
let ag=D*BigInt(n)*dj-B*(val(d,y[0])+val(d,y[1])),ap=-2n*G*val(d,y[2]),am=-2n*G*n0*(y.length===4?val(d,y[3]):0n);
let terms=[];if(am)terms.push([i-1,am]);if(ag)terms.push([i,ag]);if(ap)terms.push([i+1,ap]);
if(terms.length){active++;if(j>=n18)exterior++}
for(let k=0;k<terms.length;k++){let [a,x]=terms[k];if(!(a>=1&&a<K))throw Error('rank');if(dj)hm[i][a]+=w*dj*x;rm[0][a]+=w*hj*x;
for(let l=k;l<terms.length;l++){let [b,y]=terms[l];rm[a][b]+=w*x*y}}
}
for(let a=1;a<K;a++){gm[a][0]=gm[0][a];hm[a][0]=hm[0][a];rm[a][0]=rm[0][a];for(let b=a+1;b<K;b++){if(hm[a][b]!==hm[b][a])throw Error('H asym');rm[b][a]=rm[a][b]}}
let gqd=gm[0].slice(1).reduce((a,b)=>a+b,0n);if(gqd!==0n)throw Error('orthogonality');
let result={levels,active,exterior,scaleB:String(B),Z:String(Z),H:String(H),R:String(R),leak:String(leak),g:gm.map(r=>r.map(String)),h:hm.map(r=>r.map(String)),r:rm.map(r=>r.map(String)),seconds:(Date.now()-st)/1000};
return result
}
function evaluate(bank,old){
const abs=a=>a<0n?-a:a, gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},F=(n,d=1n)=>{if(d===0n)throw Error('zero');if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]},add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),num=a=>{let p=abs(a[0]).toString(),q=a[1].toString(),l=Math.min(16,p.length),m=Math.min(16,q.length);return (a[0]<0n?-1:1)*Number(p.slice(0,l))/Number(q.slice(0,m))*10**(p.length-l-q.length+m)},fmt=a=>a.map(String),floor=(a,s)=>{let n=a[0]*s,d=a[1];return n>=0n?n/d:-((-n+d-1n)/d)},ceil=(a,s)=>-floor(neg(a),s);
const B=BigInt(bank.scaleB),Z=BigInt(bank.Z),oldZ=BigInt(old.Z),eb=F(BigInt(old.H),B*oldZ),beta=F(-309n,100n),g=bank.g.map(r=>r.map(BigInt)),h=bank.h.map(r=>r.map(BigInt)),r=bank.r.map(r=>r.map(BigInt));
function combine(M,lambda,scale){
 let a=F(M[0][0],scale),b=F(0n),c=F(0n);
 for(let i=1;i<20;i++){b=add(b,mul(F(M[0][i],scale),lambda[i-1]));for(let j=1;j<20;j++)if(M[i][j])c=add(c,mul(F(M[i][j],scale),mul(lambda[i-1],lambda[j-1])))}
 return[a,b,c]
}
const baseLam=F(1n,B*oldZ),arms=[];
function score(G,H,R,x){const form=A=>add(A[0],add(mul(F(2n),mul(x,A[1])),mul(sq(x),A[2])));let norm=form(G),mean=div(form(H),norm),second=div(form(R),norm),variance=sub(second,sq(mean)),pole=sub(beta,mean); if(norm[0]<=0n||variance[0]<0n||pole[0]<=0n)throw Error('norm/variance/pole');let lower=sub(mean,div(variance,pole));return {mean,variance,lower,norm}}
const baseline=score([F(1n),F(0n),F(0n)],[eb,F(0n),F(0n)],[F(BigInt(old.R),B*B*oldZ),F(0n),F(0n)],F(0n));
for(let mode of ['raw','Jacobi']){
let lambda=Array.from({length:19},(_,n)=>mode==='raw'?baseLam:div(baseLam,sub(F(BigInt(n),2n),eb)));
let G=combine(g,lambda,Z),H=combine(h,lambda,Z*B),R=combine(r,lambda,Z*B*B);
let K=G.map((a,i)=>sub(mul(beta,a),H[i])),N=H.map((a,i)=>sub(mul(beta,a),R[i]));
// Stationary Temple quotient (N0+2N1 x+N2 x²)/(K0+2K1 x+K2 x²).
// Derivative/2 = (N1 K0-N0 K1)+(N2 K0-N0 K2)x+(N2 K1-N1 K2)x².
let coeff=[sub(mul(N[1],K[0]),mul(N[0],K[1])),sub(mul(N[2],K[0]),mul(N[0],K[2])),sub(mul(N[2],K[1]),mul(N[1],K[2]))];
let [a,b,c]=coeff.map(num),disc=b*b-4*a*c;if(!(disc>=0))throw Error('disc');let k=-0.5*(b+(b>=0?1:-1)*Math.sqrt(disc));let roots=c===0?[-a/b]:[k/c,a/k];
// Evaluate stationary roots only in valid K>0; select maximal quotient, no parameter/energy sweep.
let options=roots.map(x=>({x,K:num(K[0])+2*num(K[1])*x+num(K[2])*x*x,L:(num(N[0])+2*num(N[1])*x+num(N[2])*x*x)/(num(K[0])+2*num(K[1])*x+num(K[2])*x*x)})).filter(x=>Number.isFinite(x.x)&&x.K>0).sort((a,b)=>b.L-a.L);
if(!options.length)throw Error('no admissible stationary root');let x=F(BigInt(Math.round(options[0].x*2**40)),2n**40n);let row=score(G,H,R,x);
let val=Object.fromEntries(Object.entries(row).map(([k,v])=>[k,fmt(v)]));
arms.push({mode,lambda:lambda.map(fmt),G:G.map(fmt),H:H.map(fmt),R:R.map(fmt),stationary:coeff.map(fmt),roots:options,coefficient:fmt(x),values:val,U12:String(ceil(row.mean,10n**12n)),L12:String(floor(row.lower,10n**12n)),variance24:String(ceil(row.variance,10n**24n)),mean:num(row.mean),lower:num(row.lower),variance:num(row.variance),gain:num(sub(baseline.mean,row.mean)),varianceDrop:1-num(div(row.variance,baseline.variance)),lowerGain:num(sub(row.lower,F(-31518020995n,10n**10n)))})
}
return {baseline:Object.fromEntries(Object.entries(baseline).map(([k,v])=>[k,fmt(v)])),arms}
}
const index=JSON.parse(fs.readFileSync(process.argv[2],'utf8')).filter(x=>x.name==='strong-gen17');const old=JSON.parse(fs.readFileSync(process.argv[3],'utf8'))[0];let q=[];
for(const x of index){const bytes=fs.readFileSync(path.join(process.argv[4],x.sha+'.json'));const sha=crypto.createHash('sha1').update('blob '+bytes.length+'\x00').update(bytes).digest('hex');if(sha!==x.sha)throw Error('Git blob mismatch');const a=JSON.parse(bytes);if(a.length!==x.count||q.length!==x.start||a.some(v=>typeof v!=='string'||!/^[1-9][0-9]*$/.test(v)))throw Error('chunk shape');q.push(...a)}
const bank=run(q,old),result=evaluate(bank,old);console.log(JSON.stringify({bank,result},null,2));
