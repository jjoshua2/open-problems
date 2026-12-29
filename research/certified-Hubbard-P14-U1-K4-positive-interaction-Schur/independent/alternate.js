function replay(rows,files){
const st=Date.now(),S=10n**30n,D=S*S,E=-12756075488461n*10n**48n,cut=-105n*10n**59n,G=10n**24n,Q=2n**30n;
const test=(q,m)=>{if(!q)throw Error(m)},eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b),ser=a=>a.map(r=>r.map(String));
let a=18n*S/10n,b=2n*S;const cubic=x=>x*x*x-S*x*x-2n*S*S*x+S*S*S;test(cubic(a)<0n&&cubic(b)>0n&&a*a>3n*S*S,'root monotone');while(b-a>1n){let c=(a+b)>>1n;if(cubic(c)<0n)a=c;else b=c;}test(cubic(a)<0n&&cubic(b)>0n&&eq([String(a),String(b)],rows.root),'root');
let cosL=[2n*D,a*S,a*a-2n*D,a*a-b*S-D],cosU=[2n*D,b*S,b*b-2n*D,b*b-a*S-D],t=[];
for(let k=0;k<14;k++){let j=k<=7?k:14-k;t.push(j<=3?[-cosU[j],-cosL[j]]:[cosL[7-j],cosU[7-j]])}
let masks=[];for(let i=0;i<14;i++)for(let j=i+1;j<14;j++)for(let k=j+1;k<14;k++)for(let l=k+1;l<14;l++){let occ=[i,j,k,l],mask=occ.reduce((s,k)=>s+(1<<k),0);masks.push({mask,occ,k:(i+j+k+l)%14,lo:occ.reduce((s,k)=>s+t[k][0],0n),hi:occ.reduce((s,k)=>s+t[k][1],0n)})}masks.sort((a,b)=>a.mask-b.mask);
let lookup=new Map(masks.map(x=>[x.mask,x])), key=(a,b)=>a*16384+b,decode=x=>[Math.floor(x/16384),x%16384],P=[],P10=[],counts=Array(14).fill(0),minQ=[null,null];
for(let a of masks)for(let b of masks){let k=(a.k+b.k)%14;counts[k]++;if(k!==4&&k!==10)continue;let lo=a.lo+b.lo,hi=a.hi+b.hi,id=key(a.mask,b.mask),ix=k===4?0:1;test(!(lo<cut&&hi>=cut),'ambiguous');if(hi<cut){(ix?P10:P).push({key:id,lo,hi});test(P.length<=100&&P10.length<=100,'P cap')}else if(minQ[ix]===null||lo<minQ[ix])minQ[ix]=lo}
const ps=p=>p.map(x=>({key:x.key,lo:String(x.lo),hi:String(x.hi)}));test(eq(ps(P),rows.P)&&eq(ps(P10),rows.P10)&&eq(counts,rows.counts)&&minQ[0]===minQ[1]&&minQ[0]>E&&String(minQ[0])===rows.minQ,'census');let n=P.length,pi=new Map(P.map((v,i)=>[v.key,i])),p10=new Set(P10.map(x=>x.key));test(n===73&&P10.length===73,'P count');
function refl(m){let o=lookup.get(m).occ.map(k=>(14-k)%14),s=1;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(o[i]>o[j])s=-s;return[o.reduce((z,k)=>z+(1<<k),0),s]}
function reflect(x){let [a,b]=decode(x),[aa,sa]=refl(a),[bb,sb]=refl(b);return [key(aa,bb),sa*sb]}
function bilinear(m){let o=lookup.get(m).occ,out=[];for(let i=0;i<4;i++){let rem=o.slice();rem.splice(i,1);for(let j=0;j<14;j++){if(rem.includes(j))continue;let rank=rem.filter(k=>k<j).length,sg=(rank+i)%2?-1:1,x=rem.reduce((z,k)=>z+(1<<k),1<<j);out.push({to:x,sg,d:(j-o[i]+14)%14,from:o[i],dest:j})}}return out}
let cache=new Map(),bil=m=>{if(!cache.has(m))cache.set(m,bilinear(m));return cache.get(m)},mat=()=>Array.from({length:n},()=>Array(n).fill(0n)),Di=mat(),children=new Map(),vis=0,links=0,internal=0,reflChecks=0,minChild=null;
for(let j=0;j<n;j++){let p=P[j],a=decode(p.key),out=new Map();let [rk,rs]=reflect(p.key);test(p10.has(rk)&&reflect(rk)[0]===p.key&&reflect(rk)[1]===rs,'reflection P');
for(let x of bil(a[0]))for(let y of bil(a[1]))if((x.d+y.d)%14===0){test(++vis<=16000,'CAR');let k=key(x.to,y.to);out.set(k,(out.get(k)||0)+x.sg*y.sg)}
for(let m of a){let [rm,sm]=refl(m);let rb=new Map(bil(rm).map(z=>[z.from*14+z.dest,z]));for(let z of bil(m)){let r=rb.get(((14-z.from)%14)*14+(14-z.dest)%14),[rt,st]=refl(z.to);test(r&&r.to===rt&&r.sg===sm*st*z.sg&&r.d===(14-z.d)%14,'literal reflection orbital');reflChecks++}}
for(let [k,v] of out)if(v!==0){let [u,d]=decode(k),l=lookup.get(u),r=lookup.get(d),[rkey]=reflect(k),[ru,rd]=decode(rkey);test(l&&r&&(l.k+r.k)%14===4&&(lookup.get(ru).k+lookup.get(rd).k)%14===10&&p10.has(rkey)===pi.has(k),'child parity');reflChecks++;if(pi.has(k)){Di[pi.get(k)][j]=BigInt(v);internal++;}else{let lo=l.lo+r.lo;test(lo>=cut&&lo>E,'Q');if(minChild===null||lo<minChild)minChild=lo;let z=children.get(k);if(!z){z={lo,vec:[]};children.set(k,z)}z.vec.push([j,BigInt(v)]);links++;}}
}
test(vis===rows.vis&&links===rows.links&&internal===rows.internal&&children.size===rows.children&&reflChecks===rows.reflectionChecks&&String(minChild)===rows.qmin,'action census');
let Su=mat(),maxWeight=0n;for(let z of children.values()){let d=196n*(z.lo-E),q=G*D/d,rem=G*D%d,w=q+(rem?1n:0n);test((w*d>=G*D)&&((w-1n)*d<G*D),'weight');if(w>maxWeight)maxWeight=w;for(let [i,a] of z.vec)for(let [j,b] of z.vec)Su[i][j]+=w*a*b}
test(String(maxWeight)===rows.maxWeight&&eq(ser(Di),files['Di.json'])&&eq(ser(Su),files['S_u.json']),'banks');
for(let i=0;i<n;i++){test(Di[i][i]===16n,'diag');for(let j=0;j<n;j++)test(Di[i][j]===Di[j][i]&&Su[i][j]===Su[j][i],'sym')}
let M=Di.map((r,i)=>r.map((x,j)=>(x+(i===j?1n:0n))*G)),A=M.map((r,i)=>r.map((x,j)=>x+14n*Su[i][j])),X=files['X.json'].map(r=>r.map(BigInt));
test(eq(ser(M),files['M.json'])&&eq(ser(A),files['A.json']),'M,A');
let MX=mat(),AX=mat();for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++){MX[i][j]+=M[i][k]*X[k][j];AX[i][j]+=A[i][k]*X[k][j]}
let C=mat(),C0=mat();for(let i=0;i<n;i++)for(let j=0;j<n;j++){let xtax=0n;for(let k=0;k<n;k++)xtax+=X[k][i]*AX[k][j];C[i][j]=(D/G)*(Q*(MX[i][j]+MX[j][i])-xtax)+(i===j?(14n*(P[i].lo-E)-D)*Q*Q:0n);C0[i][j]=(D/G)*(G*Di[i][j]-14n*Su[i][j])+(i===j?14n*(P[i].lo-E):0n);}
const collect=k=>Object.keys(files).filter(a=>a.startsWith(k+'-')).sort().flatMap(a=>files[a]);test(eq(ser(C0),collect('oldC'))&&eq(ser(C),collect('newC')),'C bank');
function determinantChain(A,reverse){let o=Array.from({length:n},(_,i)=>reverse?n-1-i:i),m=o.map(i=>o.map(j=>A[i][j])),denom=1n,dets=[];for(let k=0;k<n;k++){let d=m[k][k];test(d>0n,'SPD '+k);dets.push(String(d));for(let j=k+1;j<n;j++)for(let i=j;i<n;i++){let z=d*m[i][j]-m[i][k]*m[k][j];test(z%denom===0n,'fraction-free');m[i][j]=m[j][i]=z/denom}denom=d;}return dets;}
let p0=determinantChain(C0,false),p1=determinantChain(C,false),r0=determinantChain(C0,true),r1=determinantChain(C,true);test(eq(p0,collect('oldPivots'))&&eq(p1,collect('newPivots'))&&p0.at(-1)===r0.at(-1)&&p1.at(-1)===r1.at(-1),'pivot receipts');
return {counts,P:n,P10:P10.length,minQ:String(minQ[0]),minChild:String(minChild),vis,links,internal,children:children.size,reflChecks,maxWeight:String(maxWeight),oldPivots:p0,newPivots:p1,oldReverse:r0,newReverse:r1,seconds:(Date.now()-st)/1000};
}
if(typeof require==='function'&&require.main===module){let fs=require('fs'),path=require('path');let rows=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),dir=process.argv[3],f={};for(let k of fs.readdirSync(dir))if(/^(Di|S_u|M|A|X|oldC-|newC-|oldPivots-|newPivots-)/.test(k))f[k]=JSON.parse(fs.readFileSync(path.join(dir,k),'utf8'));console.log(JSON.stringify(replay(rows,f),null,2));}
