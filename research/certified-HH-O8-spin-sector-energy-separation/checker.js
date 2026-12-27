
function verify(W){
const D=10n**12n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),pop=x=>x.toString(2).replace(/0/g,'').length,ms=n=>Array.from({length:256},(_,i)=>i).filter(i=>pop(i)===n),states=m=>ms(4+m).flatMap(a=>ms(4-m).map(b=>a+256*b));
const rows=[],projected=[],onePhonon=[];const U0=-10436810487520n,L0=-11037635194564n;
function op(x,from,to){if(!(x&(1<<from))||x&(1<<to))return null;let y=x^(1<<from),s=(pop(x&((1<<from)-1))+pop(y&((1<<to)-1)))%2?-1n:1n;return [y|(1<<to),s]}
for(let m=0;m<=4;m++){
let A=states(m),idx=new Map(A.map((x,i)=>[x,i])),q=W[m].map(BigInt);if(q.length!==A.length||q.some(x=>x<=0n))throw Error('positive witness');
let ds=[],adj=[],cs=[];for(let x of A){let a=x&255,b=x>>8;ds.push(pop(a&b));cs.push(Array.from({length:8},(_,i)=>((a>>i)&1)+((b>>i)&1)-1));let row=[];for(let sp=0;sp<2;sp++)for(let i=0;i<7;i++)for(let [f,t]of [[sp*8+i,sp*8+i+1],[sp*8+i+1,sp*8+i]]){let o=op(x,f,t);if(o){if(o[1]!==1n||!idx.has(o[0]))throw Error('literal CAR');row.push(idx.get(o[0]))}}if(new Set(row).size!==row.length)throw Error('dupe');adj.push(row)}
for(let i=0;i<A.length;i++)for(let j of adj[i])if(!adj[j].includes(i))throw Error('edge sym');
let lb=null,N=0n,Di=0n,T=0n,links=0,D2=0n,T1=0n;
for(let i=0;i<q.length;i++){let c=6n*BigInt(ds[i])-8n,h=adj[i].reduce((z,j)=>z+q[j],0n),l=fl(D*(c*q[i]-h),q[i]);if(lb===null||l<lb)lb=l;N+=q[i]**2n;Di+=BigInt(ds[i])*q[i]**2n;D2+=BigInt(ds[i]**2)*q[i]**2n;T-=q[i]*h;links+=adj[i].length;for(let j of adj[i])T1-=q[i]*q[j]*BigInt(cs[i].reduce((a,c,k)=>a+c*cs[j][k],0))}
let E=T+8n*Di-8n*N,ub=ce(D*E,N);rows.push({m,n:A.length,links,lb,ub,T,Di,N,E,lowerGap:lb-U0,upperGap:ub-L0});
let N1=2n*Di,H1x4=4n*T1+64n*D2-31n*N1,H01=Di,tests=[];for(let[a,b]of [[0,1],[1,4],[1,2],[1,1],[2,1],[4,1]]){let u=BigInt(a),v=BigInt(b),nn=v*v*N+u*u*N1,h=4n*v*v*E-8n*u*v*H01+u*u*H1x4;tests.push({a,b,upper:ce(D*h,4n*nn),norm:nn,energy4:h})}onePhonon.push({m,N,N1,H0:E,H01,H1x4,T1,D2,tests});
if(m===0)continue;
let B=m<4?states(m+1):[],ix=new Map(B.map((x,i)=>[x,i])),raiseLinks=A.map(x=>{let f=[];for(let i=0;i<8;i++){let o=op(x,i+8,i);if(o){if(!ix.has(o[0]))throw Error('raising sector');f.push([ix.get(o[0]),o[1]])}}return f});
let raise=v=>{let y=B.map(()=>0n);for(let i=0;i<A.length;i++)for(let [j,s] of raiseLinks[i])y[j]+=s*v[i];return y},down=y=>raiseLinks.map(f=>f.reduce((z,[j,s])=>z+s*y[j],0n)),factors=[];
for(let sp=m+1;sp<=4;sp++){let lambda=BigInt(sp*(sp+1)-m*(m+1)),v=down(raise(q));q=q.map((x,i)=>lambda*x-v[i]);factors.push(String(lambda))}
if(raise(q).some(x=>x!==0n)||q.every(x=>!x))throw Error('highest weight');
N=0n;T=0n;Di=0n;for(let i=0;i<q.length;i++){N+=q[i]**2n;Di+=BigInt(ds[i])*q[i]**2n;T-=q[i]*adj[i].reduce((a,j)=>a+q[j],0n)}E=T+8n*Di-8n*N;projected.push({m,factors,raiseLinks:raiseLinks.flat().length,N,T,Di,E,U:ce(D*E,N)})}
if(rows[1].lowerGap>=0n||rows[2].lowerGap<200000000000n||rows[3].lowerGap<1000000000000n||rows[4].lb!==-8000000000000n||projected[1].U>=rows[3].lb||projected[2].U>=rows[4].lb)throw Error('gates');
return JSON.parse(JSON.stringify({rows,projected,onePhonon},(_,x)=>typeof x==='bigint'?String(x):x));
}

const fs=require('fs'),crypto=require('crypto'),path=require('path'),idx=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),base=path.dirname(process.argv[2]),W=Array.from({length:5},()=>[]);for(let x of idx){let b=fs.readFileSync(path.join(base,x.name)),sha=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(sha!==x.sha||W[x.m].length!==x.start)throw Error('witness pin');let a=JSON.parse(b);if(a.length!==x.count)throw Error('witness count');W[x.m].push(...a)}console.log(JSON.stringify(verify(W),null,2));