
const assert=(x,m)=>{if(!x)throw Error(m||'assert')},SCALE=1000000n;
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},lcm=(a,b)=>a/gcd(a,b)*b;
const sw=(s,a,b)=>(((s>>a)^(s>>b))&1)?s^(1<<a)^(1<<b):s;
const SINGLE={name:'single',tets:[[0,1,2,3]]},PAIR={name:'pair',tets:[[0,1,2,3],[2,4,5,6]]},STRAIGHT={name:'straight',tets:[[0,1,2,3],[2,4,5,6],[7,8,0,9]],perm:[2,3,0,1,9,7,8,5,6,4]},BENT={name:'bent',tets:[[0,1,2,3],[2,4,5,6],[7,3,8,9]],perm:[1,0,3,2,7,9,8,4,6,5]};
function matrices(shape,sg=1,full=false){
 const tets=shape.tets,m=tets.length,n=1+Math.max(...tets.flat()),states=Array.from({length:1<<n},(_,i)=>i).filter(s=>full||s.toString(2).replace(/0/g,'').length===Math.floor(n/2)),d=states.length,ix=new Map(states.map((s,i)=>[s,i])),zero=()=>Array.from({length:d},()=>Array(d).fill(0n));
 let H=zero(),C=zero(),L=zero();
 for(let j=0;j<m;j++){let tet=tets[j],A=zero();
  for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){
   for(let k=0;k<d;k++){let s=states[k],u=tet[a],v=tet[b],diff=((s>>u)^(s>>v))&1;H[k][k]+=diff?-1n:1n;if(diff)H[ix.get(sw(s,u,v))][k]+=2n}
   for(let c=b+1;c<4;c++)for(let k=0;k<d;k++){let s=states[k],u=tet[a],v=tet[b],z=tet[c];A[ix.get(sw(sw(s,v,z),u,v))][k]++;A[ix.get(sw(sw(s,u,v),v,z))][k]--;}
  }
  for(let i=0;i<d;i++)for(let k=0;k<d;k++){assert(A[i][k]===-A[k][i]);C[i][k]+=BigInt(j?sg:1)*A[i][k];if(A[k][i])for(let u=0;u<d;u++)if(A[k][u])L[i][u]+=BigInt(m)*A[k][i]*A[k][u]}
 }
 let Q=zero();for(let i=0;i<d;i++)for(let k=0;k<d;k++){assert(H[i][k]===H[k][i]);assert(C[i][k]===-C[k][i]);if(C[k][i])for(let j=0;j<d;j++)if(C[k][j])Q[i][j]+=C[k][i]*C[k][j]}
 return {H,Q,L,C,states,n,d,hd:8n*BigInt(m),sd:256n*BigInt(m*m),shape};
}
function reduce(M,mat){
 let {states,n,d,shape}=mat;
 if(!shape.perm)return [{parity:[0,0],A:M,gram:Array(d).fill(1n)}];
 const map=s=>shape.perm.reduce((r,j,i)=>r|(((s>>i)&1)<<j),0),ix=new Map(states.map((s,i)=>[s,i])),q=states.map(s=>ix.get(map(s))),f=states.map(s=>ix.get(s^((1<<n)-1)));
 for(let i=0;i<d;i++){assert(q[q[i]]===i&&f[f[i]]===i&&q[f[i]]===f[q[i]]);for(let j=0;j<d;j++)assert(M[i][j]===M[q[i]][q[j]]&&M[i][j]===M[f[i]][f[j]],'symmetry')}
 let out=[];
 for(let a of [1,-1])for(let b of [1,-1]){
  let done=new Set(),orbs=[];
  for(let i=0;i<d;i++)if(!done.has(i)){
   let m=new Map();for(let [k,s] of [[i,1],[q[i],a],[f[i],b],[q[f[i]],a*b]]){m.set(k,(m.get(k)||0)+s);done.add(k)}
   let v=[...m].filter(x=>x[1]);if(v.length){let g=v.reduce((z,x)=>gcd(z,BigInt(x[1])),0n);v=v.map(([k,s])=>[k,BigInt(s)/g]);for(let [k,s] of v){assert(v.some(([j,t])=>j===q[k]&&t===BigInt(a)*s));assert(v.some(([j,t])=>j===f[k]&&t===BigInt(b)*s))}orbs.push(v);}
  }
  let gram=orbs.map(u=>u.reduce((s,x)=>s+x[1]*x[1],0n)),A=orbs.map(u=>orbs.map(v=>u.reduce((s,[i,x])=>s+v.reduce((r,[j,y])=>r+x*y*M[i][j],0n),0n)));
  out.push({parity:[a,b],A,gram});
 }
 assert(out.reduce((s,x)=>s+x.A.length,0)===d);return out;
}
function positive(A){
 let n=A.length,M=A.map(r=>r.slice()),p=1n,minDigits=9999,last=0n;
 for(let k=0;k<n;k++){let q=M[k][k];assert(q>0n,'nonpositive pivot '+k);minDigits=Math.min(minDigits,q.toString().length);last=q;
 for(let i=k+1;i<n;i++)for(let j=i;j<n;j++){let z=M[i][j]*q-M[i][k]*M[k][j];assert(z%p===0n,'Bareiss division');M[i][j]=M[j][i]=z/p}p=q;}
 return {n,minDigits,last:last.toString()};
}
function check(mat,mode,a,l){
 let {H,Q,L,hd,sd,d}=mat,D=lcm(lcm(hd,sd),SCALE);
 let M=H.map((r,i)=>r.map((v,j)=>mode==='geo'?-Q[i][j]*(D/sd)+(i===j?BigInt(l)*(D/SCALE):0n):
  v*(D/hd)+(mode==='local'?L[i][j]:-Q[i][j])*BigInt(a)*(D/sd)-(i===j?BigInt(l)*(D/SCALE):0n)));
 return reduce(M,mat).map(({A,parity})=>({parity,...positive(A)}));
}
function ray(mat){
 let {Q,sd,d}=mat;
 // integer power trial from deterministic dense seeds; exact Rayleigh, no convergence premise.
 let best=null;
 for(let seed=0;seed<12;seed++){let v=Array.from({length:d},(_,i)=>BigInt((i*101+seed*57+i*i*13+seed*i*7)%211-105));
  for(let u=0;u<80;u++){let w=Q.map(r=>r.reduce((s,v0,j)=>s+v0*v[j],0n)),mx=w.reduce((a,b)=>a>(b<0n?-b:b)?a:(b<0n?-b:b),0n);assert(mx>0n);v=w.map(x=>x*SCALE/mx);}
  let w=Q.map(r=>r.reduce((s,v0,j)=>s+v0*v[j],0n)),num=v.reduce((s,x,j)=>s+x*w[j],0n),den=sd*v.reduce((s,x)=>s+x*x,0n);
  if(!best||num*best.den>best.num*den)best={num,den,v,seed};
 }
 return {num:best.num.toString(),den:best.den.toString(),seed:best.seed,floor:Number(best.num*SCALE/best.den),v:best.v.map(String)};
}
function literalProjector(){
 let M=matrices(SINGLE,1,true),{Q,H,d}=M;
 // P=Q/16, since chi²=Q/256.
 let trace=0n;for(let i=0;i<d;i++){trace+=Q[i][i];for(let j=0;j<d;j++){
 let a=0n,b=0n;for(let k=0;k<d;k++){a+=Q[i][k]*Q[k][j];b+=H[i][k]*Q[k][j];}
 assert(a===16n*Q[i][j]&&b===-2n*Q[i][j],'rank6 chiral triplet projector');
 }}
 assert(trace===96n);return {d,rank:6,traceNumerator:trace.toString(),Hnorm:'H_t Q = -Q/2'};
}
function ceil(a,b){let q=a/b,r=a%b;return q+(r>0n?1n:0n)}
function floor(a,b){let q=a/b,r=a%b;return q-(r<0n?1n:0n)}
const U=-510783873n;
function replay(){
 let R=[];for(let [shape,geo,l] of [[SINGLE,62501,-750001],[PAIR,49528,-696872],[STRAIGHT,45438,-691611],[BENT,45779,-679196]])for(let sg of shape===SINGLE?[1]:[1,-1]){
  let M=matrices(shape,sg),r={shape:shape.name,sg,n:M.n,d:M.d,geometry:geo,geometryCheck:check(M,'geo',0,geo),geometryRay:ray(M),a:8,l,energyCheck:check(M,'macro',8,l)};
  r.cap9=ceil(U-BigInt(l)*1000n,8n).toString();assert(BigInt(r.cap9)<BigInt(r.geometryRay.floor)*1000n,'strict geometry');
  r.thermal=[0,25,50,75,100,125,150,200,250,300,350,400].map(T=>{let c=ceil(U-BigInt(l)*1000n+700000n*BigInt(T),8n);return {T_milli:T,cap9:(c<BigInt(geo)*1000n?c:BigInt(geo)*1000n).toString(),strictGeometry:c<BigInt(r.geometryRay.floor)*1000n}});
  R.push(r);
 }
 let local=[];for(let [shape,a,l] of [[PAIR,512,-506216],[STRAIGHT,68,-474346],[BENT,256,-495074]]){
  let M=matrices(shape,1),r={shape:shape.name,a,l,localCheck:check(M,'local',a,l)};
  r.floor12=floor((BigInt(l)*1000n-U)*1000n,BigInt(a)).toString();
  r.rank6Floor12=floor((BigInt(l)*1000n-U)*16000n,BigInt(a)).toString();
  r.thermal=[0,1,5,10,20,25,40,50,51,52,53,75,100].map(T=>{let num=(BigInt(l)*1000n-U-700000n*BigInt(T))*1000n,f=num>0n?floor(num,BigInt(a)):0n;return {T_milli:T,floor12:f.toString(),positive:f>0n,rank6Floor12:(f*16n).toString()}});
  local.push(r);
 }
 let rejected=false,reason='';try{check(matrices(STRAIGHT,1),'local',68,-474300)}catch(e){rejected=true;reason=e.message}assert(rejected);
 return {macro:R,local,projector:literalProjector(),negative:{rejected,reason}};
}

const coords={single:[[0,0],[1,0],[1,1],[0,1]],pair:[[0,0],[1,0],[1,1],[0,1],[2,1],[2,2],[1,2]],straight:[[0,0],[1,0],[1,1],[0,1],[2,1],[2,2],[1,2],[-1,-1],[0,-1],[-1,0]],bent:[[0,0],[1,0],[1,1],[0,1],[2,1],[2,2],[1,2],[-1,1],[0,2],[-1,2]]};
function geometry(L,shape,broken='',cycles=[0]){
 assert(L>=4&&L%2===0,'compatible even period');
 let mod=x=>(x%L+L)%L,id=(x,y)=>mod(x)+L*mod(y),N=L*L,ids=[],T=new Map(),B=new Map(),site=Array(N).fill(0),inc=new Map(),pB=new Map();
 const key=(a,b)=>a<b?a+':'+b:b+':'+a,count=(m,k)=>m.set(k,(m.get(k)||0)+1);
 for(let x=0;x<L;x++)for(let y=0;y<L;y++)if((x+y)%2===0){
  let tet=[[x,y],[x+1,y],[x+1,y+1],[x,y+1]].map(([a,b])=>id(a,b)),sig=x%2===0?1:-1,label=tet.slice().sort((a,b)=>a-b).join(':');assert(!T.has(label));T.set(label,{tet,sig,x,y});ids.push({x,y,sig});
  for(let j of tet)site[j]++;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)count(B,key(tet[i],tet[j]));
 }
 assert(T.size*2===N&&site.every(x=>x===2)&&B.size===3*N&&[...B.values()].every(x=>x===1));
 let expect=new Set();for(let x=0;x<L;x++)for(let y=0;y<L;y++){
   expect.add(key(id(x,y),id(x+1,y)));expect.add(key(id(x,y),id(x,y+1)));
   if((x+y)%2===0){expect.add(key(id(x,y),id(x+1,y+1)));expect.add(key(id(x+1,y),id(x,y+1)));}
 }
 assert(expect.size===B.size&&[...expect].every(k=>B.has(k)));
 const cyc=(a,b)=>a.some((_,i)=>a.every((v,j)=>v===b[(i+j)%4]));
 let paths=0;for(let {x,y,sig} of ids)for(let k of cycles){
  if(broken==='missing'&&paths===0){broken='skipped';continue}
  let v=coords[shape.name].map(([a,b])=>{for(let i=0;i<k;i++)[a,b]=[1-b,a];return id(x+a,y+b)});
  assert(new Set(v).size===v.length,'patch injection');
  for(let j=0;j<shape.tets.length;j++){
   let tet=shape.tets[j].map(i=>v[i]);if(broken==='orient'&&paths===0&&j===0)[tet[1],tet[3]]=[tet[3],tet[1]];
   let label=tet.slice().sort((a,b)=>a-b).join(':'),t=T.get(label);assert(t&&cyc(tet,t.tet),'CCW patch orientation');assert(t.sig===sig*(j?-1:1),'staggered tetra signs');count(inc,label);
   for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)count(pB,key(tet[a],tet[b]));
  }
  paths++;
 }
 let m=shape.tets.length,coverage=cycles.length*m;
 assert(paths===cycles.length*T.size&&inc.size===T.size&&[...inc.values()].every(v=>v===coverage),'tetra cover');
 assert(pB.size===B.size&&[...pB.values()].every(v=>v===coverage),'bond cover');
 return {shape:shape.name,L,N,tetra:T.size,bonds:B.size,patches:paths,coverage};
}
function geometryReplay(){let out=[];for(let L of [4,6,8,12,16])for(let [shape,cycles] of [[SINGLE,[0]],[PAIR,[0,1,2,3]],[STRAIGHT,[0,1]],[BENT,[0,1,2,3]]])out.push(geometry(L,shape,'',cycles));let negative=[];for(let [L,b] of [[2,''],[4,'missing'],[4,'orient']]){let ok=false;try{geometry(L,BENT,b,[0,1,2,3])}catch(e){ok=true;negative.push({L,b,reason:e.message})}assert(ok)}return {out,negative}}

function pauliReplay(){
 // 8*chi / i from literal Pauli action, dot with 2*[swap,swap].
 let seen=0;
 const perms=[[0,1,2,1],[1,2,0,1],[2,0,1,1],[1,0,2,-1],[0,2,1,-1],[2,1,0,-1]];
 const sw=(s,a,b)=>(((s>>a)^(s>>b))&1)?s^(1<<a)^(1<<b):s;
 for(let s=0;s<8;s++){let A=Array(8).fill(0);
  for(let [a,b,c,w] of perms){let t=s,coef=w;
    for(let [site,color] of [[0,a],[1,b],[2,c]]){let bit=(s>>site)&1;if(color===0)t^=1<<site;else if(color===1){coef*=bit?-1:1;t^=1<<site}else coef*=bit?-1:1}
    A[t]+=coef;
  }
  let B=Array(8).fill(0);B[sw(sw(s,1,2),0,1)]+=2;B[sw(sw(s,0,1),1,2)]-=2;
  assert(A.every((v,i)=>v===B[i]),'literal chi sign');seen+=8;
 }
 return {entries:seen,sign:"8 chi / i = 2 [P01,P12]"};
}

function frac(n,d=1n){assert(d!==0n);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]}
const addf=(a,b)=>frac(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mulf=(a,b)=>frac(a[0]*b[0],a[1]*b[1]),divf=(a,b)=>frac(a[0]*b[1],a[1]*b[0]),subf=(a,b)=>addf(a,[-b[0],b[1]]);
const fceil=(a,D)=>ceil(a[0]*D,a[1]),ffloor=(a,D)=>floor(a[0]*D,a[1]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
function expnegUpper(x){let term=[1n,1n],s=term;for(let i=1n;i<=80n;i++){term=divf(mulf(term,x),[i,1n]);s=addf(s,term)}return frac(s[1],s[0]);}
function logUpper(x){let k=0n;while(!lt(x,[2n,1n])){x=divf(x,[2n,1n]);k++}assert(!lt(x,[1n,1n]));
 function inner(z){let z2=mulf(z,z),p=z,s=[0n,1n];for(let i=0n;i<40n;i++){s=addf(s,divf(p,[2n*i+1n,1n]));p=mulf(p,z2)}let tail=divf(p,mulf([81n,1n],subf([1n,1n],z2)));return mulf([2n,1n],addf(s,tail))}
 return addf(inner(divf(subf(x,[1n,1n]),addf(x,[1n,1n]))),mulf([k,1n],inner([1n,3n])));
}
function entropyReplay(R){
 let β=[3n,2n],D=10n**20n,ex1=frac(fceil(expnegUpper(β),D),D),ex3=frac(fceil(expnegUpper(mulf(β,[3n,1n])),D),D),
 Z=addf(addf([2n,1n],mulf([9n,1n],ex1)),mulf([5n,1n],ex3)),a=divf(addf(mulf([3n,2n],β),logUpper(Z)),[4n,1n]),A=[913025n,1000000n],b=[3n,4n];
 assert(lt(a,A));let rows=[];
 for(let T of [0,1,5,10,20,25,40,50,51,52,53,60,64,65,66,75,100,125,150,200,250,300,350,400,500]){
   let t=[BigInt(T),1000n],U0=[U,1000000000n],trivial=addf(U0,mulf(t,[7n,10n])),den=subf([1n,1n],mulf(t,b)),e=divf(addf(U0,mulf(t,A)),den);assert(den[0]>0n);
   if(lt(trivial,e))e=trivial;
   let caps=R.macro.map(r=>{let c=divf(subf(e,[BigInt(r.l),SCALE]),[BigInt(r.a),1n]);let c9=fceil(c,1000000000n),geo=BigInt(r.geometry)*1000n;if(geo<c9)c9=geo;return {shape:r.shape,sg:r.sg,cap9:c9.toString(),strictVsGeometry:c9<BigInt(r.geometryRay.floor)*1000n}});
   let locals=R.local.map(r=>{let c=divf(subf([BigInt(r.l),SCALE],e),[BigInt(r.a),1n]),v=ffloor(c,1000000000000n);if(v<0n)v=0n;return {shape:r.shape,floor12:v.toString(),rank6Floor12:(v*16n).toString()};});
   rows.push({T_milli:T,eUpper12:fceil(e,1000000000000n).toString(),entropyStrict:lt(e,trivial),caps,locals});
 }
 return {aUpper12:fceil(a,1000000000000n).toString(),aFrozen:A.map(String),beta:β.map(String),rows};
}

function conditionalReplay(R){
 const D=10n**20n,ex=x=>frac(fceil(expnegUpper(x),D),D);
 const e1=ex([1n,1n]),e3=ex([3n,1n]);let params=[];
 for(let z of [2,4,6,8]){
  let Z=addf(addf([2n,1n],mulf([3n,1n],e1)),addf(mulf([6n,1n],ex([BigInt(1+z),1n])),mulf([5n,1n],e3)));
  let a=divf(addf([3n,2n],logUpper(Z)),[4n,1n]),A=frac(fceil(a,1000000n),1000000n);params.push({z,A:a.map(String),A6:fceil(a,1000000n).toString(),aU:A});
 }
 let r=R.local.find(r=>r.shape==='straight'),l=[BigInt(r.l),SCALE],lam=[BigInt(r.a),1n],U0=[U,1000000000n],rows=[];
 for(let T of [0,100,250,400,500,600,650,660,700,750,800,820,827,828,830,900,1000]){
  let t=[BigInt(T),10000n],f=subf([1n,1n],mulf(t,[1n,2n])),out=[];assert(f[0]>0n);
  for(let p of params){let num=subf(subf(mulf(f,l),mulf(t,p.aU)),U0),den=addf(mulf(f,lam),mulf(t,[4n*BigInt(p.z),1n])),lb=ffloor(divf(num,den),1000000000000n);if(lb<0n)lb=0n;out.push({z:p.z,p12:lb.toString(),rank6Floor12:(16n*lb).toString()})}
  rows.push({T_1e4:T,rows:out,best:out.reduce((a,b)=>BigInt(a.p12)>=BigInt(b.p12)?a:b)});
 }
 return {params:params.map(({aU,...p})=>p),rows};
}

function distinctObservableControl(){
 const M=matrices(SINGLE,1,true),v=Array(16).fill(0n);v[5]=v[10]=1n;v[6]=v[9]=-1n;
 assert(M.C.every(r=>r.reduce((a,x,j)=>a+x*v[j],0n)===0n),'singlet pair mean chirality zero');
 let w=Array(16).fill(0n);for(let j=0;j<16;j++){w[sw(sw(j,1,2),0,1)]+=v[j];w[sw(sw(j,0,1),1,2)]-=v[j]}
 let num=w.reduce((a,x)=>a+x*x,0n),den=16n*v.reduce((a,x)=>a+x*x,0n);assert(num*16n===den*3n);
 return {state:"product of two singlets",tetraMeanSquare:0,individualTriangleSquare:"3/16",norm:"4"};
}

function finalReplay(){let R=replay();return {arithmetic:R,geometry:geometryReplay(),literal:pauliReplay(),distinctObservable:distinctObservableControl(),entropy:entropyReplay(R),conditional:conditionalReplay(R)}}
console.log(JSON.stringify(finalReplay(),null,2));
