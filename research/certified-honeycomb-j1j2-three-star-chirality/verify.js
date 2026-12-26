
const assert=(x,m)=>{if(!x)throw Error(m||'assert')};
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
const lcm=(a,b)=>a/gcd(a,b)*b;
const SCALE=1000000n;
function mat(stars,g,kind,sg){
 const m=stars.length,n=1+Math.max(...stars.flat()),states=Array.from({length:1<<n},(_,i)=>i).filter(i=>i.toString(2).replace(/0/g,'').length===n/2),d=states.length,ix=new Map(states.map((x,i)=>[x,i])),zero=()=>Array.from({length:d},()=>Array(d).fill(0n));
 const H=zero(),C=zero(),S=zero();
 const sw=(s,a,b)=>(((s>>a)^(s>>b))&1)?s^(1<<a)^(1<<b):s;
 const dot=(a,b,w)=>{for(let j=0;j<d;j++){let s=states[j],diff=((s>>a)^(s>>b))&1;H[j][j]+=diff?-w:w;if(diff)H[ix.get(sw(s,a,b))][j]+=2n*w}};
 const comm=(a,b,c,w)=>{for(let j=0;j<d;j++){let s=states[j];C[ix.get(sw(sw(s,b,c),a,b))][j]+=w;C[ix.get(sw(sw(s,a,b),b,c))][j]-=w}};
 stars.forEach(([r,a,b,c],j)=>{
   for(let v of [a,b,c])dot(r,v,10n);
   for(let [u,v] of [[a,b],[b,c],[c,a]])dot(u,v,g===25?5n:6n);
   const sign=BigInt(j?sg:1),lc=[6n,0n,3n,3n][kind],mc=[0n,2n,1n,-1n][kind];
   comm(a,b,c,lc*sign);for(let [u,v] of [[a,b],[b,c],[c,a]])comm(r,u,v,mc*sign);
 });
 for(let i=0;i<d;i++)for(let j=0;j<d;j++){assert(H[i][j]===H[j][i]);assert(C[i][j]===-C[j][i]);for(let k=0;k<d;k++)S[i][j]+=C[k][i]*C[k][j]}
 return {H,S,C,n,d,hd:80n*BigInt(m),sd:576n*BigInt(m*m)};
}
function positive(A){
 let n=A.length,M=A.map(r=>r.slice()),p=1n,minDigits=1e6,last=0n;
 for(let k=0;k<n;k++){
  const q=M[k][k];assert(q>0n,'nonpositive pivot '+k);minDigits=Math.min(minDigits,q.toString().length);last=q;
  for(let i=k+1;i<n;i++)for(let j=i;j<n;j++){let z=M[i][j]*q-M[i][k]*M[k][j];assert(z%p===0n,'Bareiss exact');M[i][j]=M[j][i]=z/p}p=q;
 }
 return {n,minDigits,last:last.toString()};
}
function check({H,S,hd,sd,d},a,l,mode){
 let D=lcm(lcm(hd,sd),SCALE),A=H.map((r,i)=>r.map((x,j)=>mode==='geo'?-S[i][j]*(D/sd)+(i===j?BigInt(l)*(D/SCALE):0n):x*(D/hd)-BigInt(a)*S[i][j]*(D/sd)-(i===j?BigInt(l)*(D/SCALE):0n)));
 return positive(A);
}
function ray({S,sd,d}){
 let best=null;
 for(let seed=0;seed<d;seed++){
  let v=Array(d).fill(0n);v[seed]=1n;
  for(let it=0;it<40;it++){
   let w=S.map(r=>r.reduce((a,x,j)=>a+x*v[j],0n)),mx=w.reduce((a,b)=>a>(b<0n?-b:b)?a:(b<0n?-b:b),0n);if(!mx)break;v=w.map(x=>x*1000000n/mx);
  }
  let w=S.map(r=>r.reduce((a,x,j)=>a+x*v[j],0n)),num=v.reduce((a,x,j)=>a+x*w[j],0n),den=sd*v.reduce((a,x)=>a+x*x,0n);
  if(!best||num*best.den>best.num*den)best={num,den,v,seed};
 }
 return {num:best.num.toString(),den:best.den.toString(),seed:best.seed,v:best.v.map(String),floor:Number(best.num*SCALE/best.den)};
}
const stars4=[[0,1,2,3]],stars6=[[0,1,2,3],[1,0,4,5]],stars8=[[0,1,2,3],[1,0,4,5],[2,6,0,7]];
const geos={4:[187501,187501,83334,187501],6:[187501,104167,69445,104167],8:[144431,74505,54121,71825]};
const sel={25:[[2,-669058],[12,-1295933],[6,-529764],[24,-2143129]],30:[[4,-956789],null,[8,-600932],null]};
const pair={25:[[6,-1490554],null,[6,-562501],null],30:[[8,-1890570],null,[6,-600001],null]};
const U={25:-426719952n,30:-417390351n};
const ceil=(a,b)=>{assert(b>0n);let q=a/b,r=a%b;return q+(r>0n?1n:0n)};
function replay(){
 let G=[],R=[];
 for(let n of [4,6,8])for(let kind=0;kind<4;kind++)for(let sg of n===4?[1]:[1,-1]){
   let M=mat(n===4?stars4:n===6?stars6:stars8,25,kind,sg),geo=geos[n][kind],cert=check(M,0,geo,'geo'),witness=ray(M);assert(witness.floor<=geo);
   G.push({n,kind,sg,geo,cert,witness});
 }
 for(let g of [25,30])for(let kind=0;kind<4;kind++)for(let sg of [1,-1]){
  let G8=G.find(x=>x.n===8&&x.kind===kind&&x.sg===sg),r={g,kind,sg,geometry:G8.geo,geometryRayFloor:G8.witness.floor,selection:sel[g][kind],pair:pair[g][kind]};
  if(r.selection){let [a,l]=r.selection,M=mat(stars8,g,kind,sg),cert=check(M,a,l,'energy'),cap=ceil((U[g]-BigInt(l)*1000n),BigInt(a)),strict=cap<BigInt(G8.witness.floor)*1000n;
   assert(strict,'strict vs geometry-only lower witness');r.cert=cert;r.cap9=cap.toString();r.thermal=[];
   for(let T of [0,10,25,50,75,100,125,150,200,300,400]){let capT=ceil((U[g]-BigInt(l)*1000n+700000n*BigInt(T)),BigInt(a));r.thermal.push({T_milli:T,cap9:(capT<BigInt(G8.geo)*1000n?capT:BigInt(G8.geo)*1000n).toString(),strictVsExactGeomRay:capT<BigInt(G8.witness.floor)*1000n});}
  }
  if(r.pair){let [a,l]=r.pair; r.pairCert=check(mat(stars6,g,kind,sg),a,l,'energy');r.pairCap9=ceil((U[g]-BigInt(l)*1000n),BigInt(a)).toString();}
  R.push(r);
 }
 return {geometry:G,energy:R};
}

function geometry(L,broken=false,flip=false){
 const sites=[];for(let a=0;a<2;a++)for(let x=0;x<L;x++)for(let y=0;y<L;y++)sites.push([a,x,y]);
 const mod=x=>(x%L+L)%L,id=(a,x,y)=>a*L*L+mod(x)*L+mod(y),N=sites.length;
 const nbr=sites.map(([a,x,y])=>a?[id(0,x,y),id(0,x+1,y),id(0,x,y+1)]:[id(1,x,y),id(1,x-1,y),id(1,x,y-1)]);
 const key=(a,b)=>a<b?a+":"+b:b+":"+a,nn=new Map(),nnn=new Map(),count=(M,k,v=1)=>M.set(k,(M.get(k)||0)+v);
 for(let c=0;c<N;c++){assert(new Set(nbr[c]).size===3);for(let a of nbr[c]){assert(nbr[a].includes(c));count(nn,key(c,a));}for(let i=0;i<3;i++)count(nnn,key(nbr[c][i],nbr[c][(i+1)%3]));}
 assert([...nn.values()].every(x=>x===2)&&nn.size===3*N/2);
 assert([...nnn.values()].every(x=>x===1)&&nnn.size===3*N);
 for(let k of nnn.keys())assert(!nn.has(k));
 const cover=Array(N).fill(0),pNN=new Map(),pNNN=new Map();
 function cyclic(a,b){return b.some((_,i)=>a.every((x,j)=>x===b[(i+j)%3]))}
 for(let c=0;c<N;c++)for(let i=0;i<3;i++){
   if(broken&&c===0&&i===0)continue;
   let a=nbr[c][i],b=nbr[c][(i+1)%3],r=nbr[c][(i+2)%3],j=nbr[a].indexOf(c),k=nbr[b].indexOf(c);
   const v=[c,a,b,r,nbr[a][(j+1)%3],nbr[a][(j+2)%3],nbr[b][(k+2)%3],nbr[b][(k+1)%3]];
   assert(new Set(v).size===8,'injectivity');
   if(flip&&c===0&&i===0)[v[6],v[7]]=[v[7],v[6]];
   for(let st of stars8){
    let [z,...leaf]=st.map(x=>v[x]);assert(cyclic(leaf,nbr[z]),'CCW orientation mismatch');cover[z]++;
    for(let u of leaf)count(pNN,key(z,u));
    for(let j=0;j<3;j++)count(pNNN,key(leaf[j],leaf[(j+1)%3]));
   }
 }
 assert(cover.every(x=>x===9),'star coverage');assert(pNN.size===nn.size&&[...pNN.values()].every(x=>x===18));assert(pNNN.size===nnn.size&&[...pNNN.values()].every(x=>x===9));
 return {L,N,paths:3*N,NN:nn.size,NNN:nnn.size,starIncidence:9,NNIncidence:18,NNNIncidence:9};
}
function geomReplay(){let out=[3,4,5,8].map(L=>geometry(L)),negative=[];for(let [L,b,f] of [[2,false,false],[4,true,false],[4,false,true]]){let thrown=false;try{geometry(L,b,f)}catch(e){thrown=true;negative.push({L,b,f,error:e.message})}assert(thrown,'negative accepted')};return{out,negative}}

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

function controls(){
 let single=[25,30].map(g=>({g,cert:check(mat(stars4,g,2,1),6,g===25?-562501:-600001,'energy')}));
 let rejected=false,reason='';try{check(mat(stars8,25,0,1),2,-669000,'energy')}catch(e){rejected=true;reason=e.message}assert(rejected,'incorrect stronger cut accepted');
 return {single,rejected,reason};
}
console.log(JSON.stringify({arithmetic:replay(),geometry:geomReplay(),literal:pauliReplay(),controls:controls()},null,2));
