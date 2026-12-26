
function inflateBase64(s){
 const chars="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",map=new Map([...chars].map((c,i)=>[c,i]));
 let bx=[],acc=0,bits=0;for(let c of s.replace(/\s/g,'')){if(c==='=')break;let d=map.get(c);if(d===undefined)throw Error('base64');acc=(acc<<6)|d;bits+=6;if(bits>=8){bits-=8;bx.push((acc>>bits)&255)}}
 let b=Uint8Array.from(bx),pos=16,out=[];
 const check=(x,m)=>{if(!x)throw Error(m||'assert')};
 check((b[0]&15)===8&&((b[0]<<8)+b[1])%31===0&&!(b[1]&32),'zlib header');
 const read=n=>{let x=0;for(let j=0;j<n;j++){check(pos<8*(b.length-4),'deflate bounds');x|=((b[pos>>3]>>(pos&7))&1)<<j;pos++}return x};
 function tree(lens){let count=Array(16).fill(0),next=Array(16).fill(0),tables=Array.from({length:16},()=>new Map());for(let l of lens){check(l>=0&&l<=15);if(l)count[l]++}let code=0;for(let l=1;l<=15;l++){code=(code+count[l-1])<<1;next[l]=code;check(code+count[l]<=1<<l,'oversubscribe')};for(let i=0;i<lens.length;i++)if(lens[i])tables[lens[i]].set(next[lens[i]]++,i);return tables}
 function dec(t){let x=0;for(let l=1;l<=15;l++){x=(x<<1)|read(1);if(t[l].has(x))return t[l].get(x)}throw Error('bad huffman')}
 const lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];
 let last=0;while(!last){
  last=read(1);let ty=read(2);if(ty===0){pos=(pos+7)&~7;let len=read(16),nlen=read(16);check((len^nlen)===65535);while(len--)out.push(read(8));continue}
  let T,D;if(ty===1){T=tree(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));D=tree(Array(32).fill(5))}
  else if(ty===2){
   let hl=read(5)+257,hd=read(5)+1,hc=read(4)+4,ord=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15],cl=Array(19).fill(0);for(let i=0;i<hc;i++)cl[ord[i]]=read(3);let U=tree(cl),lens=[];while(lens.length<hl+hd){let a=dec(U);if(a<=15)lens.push(a);else{let n,v;if(a===16){check(lens.length>0);n=read(2)+3;v=lens.at(-1)}else if(a===17){n=read(3)+3;v=0}else if(a===18){n=read(7)+11;v=0}else throw Error('code lengths');while(n--)lens.push(v)}check(lens.length<=hl+hd)}
   T=tree(lens.slice(0,hl));D=tree(lens.slice(hl));
  }else throw Error('reserved block');
  while(true){let x=dec(T);if(x<256)out.push(x);else if(x===256)break;else{let i=x-257;check(i>=0&&i<lb.length);let len=lb[i]+read(le[i]),j=dec(D);check(j<db.length);let dist=db[j]+read(de[j]);check(dist<=out.length);while(len--)out.push(out[out.length-dist])}}
 }
 let a=1,c=0;for(let z of out){a=(a+z)%65521;c=(c+a)%65521}let ad=(c*65536+a)>>>0,w=(b[b.length-4]*2**24+b[b.length-3]*65536+b[b.length-2]*256+b[b.length-1])>>>0;check(ad===w,'adler');
 let str="";for(let i=0;i<out.length;i+=20000)str+=String.fromCharCode(...out.slice(i,i+20000));return {text:str,adler:ad,bytes:out.length}
}

function buildVertices(C){
 const E=128-2*C,types=[];for(let a=0;a<=3;a++)for(let b=a;b<=3;b++){let jump=3-a-b;if(C+jump<0||C+jump>56)continue;types.push({a,b,jump,q:[3,4,6,12][a]+[3,4,6,12][b]})}
 let vs=[];for(let i=0;i<types.length;i++)if(types[i].q*E<=768)vs.push({i,j:i,wi:E,wj:0,den:1});
 for(let i=0;i<types.length;i++)for(let j=0;j<types.length;j++){
  let l=types[i].q,h=types[j].q;if(l*E>=768||h*E<=768)continue;let d=h-l,hi=768-l*E,lo=E*d-hi;vs.push({i,j,wi:lo,wj:hi,den:d});
 }
 return {C,E,types,vs};
}
function envelopes(){
 let G=Array.from({length:57},(_,C)=>buildVertices(C)),S=[],P=[];
 for(let b=0;b<=56;b++){S[b]=[];P[b]=[];for(let a=0;a<b;a++){
  const phi=x=>Math.max(0,Math.min(b-a,x-a));let sm=0,lp=0;
  for(let {C,E,types,vs} of G){let h=phi(C),weights=types.map(x=>(phi(C+x.jump)-h)**2);let mx=Math.max(...weights);sm=Math.max(sm,E*mx);for(let {i,j,wi,wj,den} of vs)lp=Math.max(lp,Number(BigInt(wi*weights[i]+wj*weights[j])/BigInt(den)));}
  S[b][a]=sm;P[b][a]=lp;
 }}
 return {S,P,G};
}

function boundaryLower(n){
 if(!Number.isSafeInteger(n)||n<0||n>32)throw Error('size');if(n===0)return 0;
 let b=16;for(let r=1;r<=8;r++)for(let c=1;c<=8;c++)if(r*c>=n)b=Math.min(b,2*(r+c));return b;
}
function nonisolatedBoundary(C){
 if(C===0)return 0;
 let b=1000;for(let n=1;n<=Math.min(32,2*C);n++){let m=4*n-2*C;if(m>=boundaryLower(n))b=Math.min(b,m)}
 // empty level can be overinclusive but never reject feasible; actual 0..56 counts all have possible? allow no vertices if impossible.
 return b;
}
function det3(A){return A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0])}
function strongVertices(C){
 let E=128-2*C,B=nonisolatedBoundary(C),types=[];for(let a=0;a<=3;a++)for(let b=a;b<=3;b++){let jump=3-a-b;if(C+jump<0||C+jump>56)continue;types.push({a,b,jump,q:[3,4,6,12][a]+[3,4,6,12][b],k:Number(a>0)+Number(b>0)})}
 let vs=[],check=(idx,w,den)=>{if(den<0){w=w.map(x=>-x);den=-den}if(!den||w.some(x=>x<0)||w.reduce((a,b)=>a+b,0)!==E*den)return;
   if(w.reduce((s,x,i)=>s+x*types[idx[i]].q,0)>768*den||w.reduce((s,x,i)=>s+x*types[idx[i]].k,0)<2*B*den)return;
   vs.push({idx,w,den});
 };
 for(let i=0;i<types.length;i++)check([i],[E],1);
 for(let i=0;i<types.length;i++)for(let j=i+1;j<types.length;j++)for(let [k,m] of [['q',768],['k',2*B]]){let a=types[i][k],b=types[j][k],d=b-a;check([i,j],[E*b-m,m-E*a],d)}
 for(let i=0;i<types.length;i++)for(let j=i+1;j<types.length;j++)for(let k=j+1;k<types.length;k++){
   let idx=[i,j,k],A=[idx.map(()=>1),idx.map(i=>types[i].q),idx.map(i=>types[i].k)],d=det3(A),rhs=[E,768,2*B];
   if(d){let w=idx.map((_,t)=>det3(A.map((r,z)=>r.map((x,y)=>y===t?rhs[z]:x))));check(idx,w,d)}
 }
 return {C,E,B,types,vs};
}
function strongEnvelopes(){
 let G=Array.from({length:57},(_,C)=>strongVertices(C)),P=[];
 for(let b=0;b<=56;b++){P[b]=[];for(let a=0;a<b;a++){let mx=0;const phi=x=>Math.max(0,Math.min(b-a,x-a));
   for(let {C,types,vs} of G){let h=phi(C),w=types.map(x=>(phi(C+x.jump)-h)**2);for(let {idx,w:mass,den} of vs){let num=idx.reduce((s,x,i)=>s+w[x]*mass[i],0);mx=Math.max(mx,Number(BigInt(num)/BigInt(den)));}}
   P[b][a]=mx;
 }}
 return{P,G};
}

const choose=(n,k)=>{if(k<0||k>n||n<0)return 0n;let p=1n;for(let i=1;i<=k;i++)p=p*BigInt(n-k+i)/BigInt(i);return p};
const pop=s=>s.toString(2).replace(/0/g,'').length,add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v);
function rankBounds(){
 // Distribution of horizontal mixed edges with fixed global rank, independent of vertical.
 let row=new Map();for(let s=0;s<256;s++){let p=pop(s),c=0;for(let i=0;i<8;i++)c+=((s>>i)^(s>>((i+1)%8)))&1;add(row,[p,c].join(','),1n)}
 let D=new Map([['0,0',1n]]);for(let j=0;j<8;j++){let E=new Map();for(let [key,v] of D)for(let [key2,w] of row){let[p,c]=key.split(',').map(Number),[q,d]=key2.split(',').map(Number);if(p+q<=32&&p+q+8*(7-j)>=32)add(E,[p+q,c+d].join(','),v*w)}D=E}
 let h=Array(65).fill(0n);for(let [key,v] of D){let[p,c]=key.split(',').map(Number);if(p===32)h[c]+=v}
 // 16 translated 4x4 open tilings: every actual bond belongs to 12 of 16.
 let tile=new Map();for(let s=0;s<65536;s++){let p=pop(s),c=0;for(let y=0;y<4;y++)for(let x=0;x<4;x++){let i=y*4+x;if(x<3)c+=((s>>i)&1)*((s>>(i+1))&1);if(y<3)c+=((s>>i)&1)*((s>>(i+4))&1)}add(tile,[p,c].join(','),1n)}
 D=new Map([['0,0',1n]]);for(let j=0;j<4;j++){let E=new Map();for(let [key,v] of D)for(let [key2,w] of tile){let[p,c]=key.split(',').map(Number),[q,d]=key2.split(',').map(Number);if(p+q<=32&&p+q+16*(3-j)>=32)add(E,[p+q,c+d].join(','),v*w)}D=E}
 let k=Array(97).fill(0n);for(let [key,v] of D){let[p,c]=key.split(',').map(Number);if(p===32)k[c]+=v}
 let dim=choose(64,32);if(h.reduce((a,b)=>a+b,0n)!==dim||k.reduce((a,b)=>a+b,0n)!==dim)throw Error('rank coverage');
 let R=[];for(let b=0;b<=56;b++){let E=128-2*b,H=2n*h.slice(0,Math.floor(E/2)+1).reduce((a,b)=>a+b,0n),T=16n*k.slice(Math.ceil(3*b/4)).reduce((a,b)=>a+b,0n),M=0n;for(let j=0;j<=Math.floor(E/4)&&j<=32;j+=2)M+=4n*choose(32,j)*2n**BigInt(j)*choose(32-j,(32-j)/2);let r=[dim,H,T,M,b===56?16n:dim].reduce((a,b)=>a<b?a:b);R.push({b,row:H.toString(),tile:T.toString(),matching:M.toString(),rank:r.toString()})}
 return{dim:dim.toString(),horizontal:h.map(String),tile:k.map(String),rows:R};
}

const assert=(x,m)=>{if(!x)throw Error(m||'assert')},gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a},F=(a,b=1n)=>{if(typeof a==='string'){let s=a.split('/');a=BigInt(s[0]);b=s.length>1?BigInt(s[1]):1n;}else a=BigInt(a);b=BigInt(b);assert(b!==0n);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},A=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),N=x=>[-x[0],x[1]],S=(x,y)=>A(x,N(y)),M=(x,y)=>F(x[0]*y[0],x[1]*y[1]),D=(x,y)=>F(x[0]*y[1],x[1]*y[0]),C=(x,y)=>x[0]*y[1]-y[0]*x[1],min=(a,b)=>C(a,b)<=0n?a:b,max=(a,b)=>C(a,b)>=0n?a:b,str=x=>x.join('/');
const ONE=F(1),ZERO=F(0),U=F('-4003314469/390625000'),L1=F('-1217748933174571772731/37500000000000000000'),L2=F('-183614/9375'),SQ2=F('1414213562373096/1000000000000000'),L0=S(F(-28),M(F(16),SQ2)),Ldiag=F(-128);
assert(C(M(SQ2,SQ2),F(2))>0n);
const donors=[{name:'V2',L:L2,s:F(2)},{name:'V1',L:L1,s:F(3)},{name:'free',L:L0,s:F(4)},{name:'diagonal',L:Ldiag,s:F(6)}];
function freeSpectrum(){
 let cs=[[2,0],[0,1],[0,0],[0,-1],[-2,0],[0,-1],[0,0],[0,1]],neg=0,zero=0,sa=0,sb=0;
 function sign(a,b){if(a===0)return Math.sign(b);if(b===0)return Math.sign(a);if(Math.sign(a)===Math.sign(b))return Math.sign(a);let v=a*a-2*b*b;return Math.sign(v)*Math.sign(a)}
 for(let x of cs)for(let y of cs){let a=-(x[0]+y[0]),b=-(x[1]+y[1]),s=sign(a,b);if(s<0){neg++;sa+=a;sb+=b}else if(s===0)zero++}
 assert(neg===25&&zero===14&&sa===-28&&sb===-16&&neg<=32&&neg+zero>=32);return {neg,zero,sa,sb,L0:str(L0),sqrtUpper:str(SQ2)};
}
function taylor(x,n=180){let [a,b]=x,f=[1n];for(let i=1;i<=n;i++)f.push(f[i-1]*BigInt(i));let sum=0n;for(let j=0;j<=n;j++)sum+=a**BigInt(j)*b**BigInt(n-j)*(f[n]/f[j]);return F(sum,f[n]*b**BigInt(n))}
function ceil15(x){let a=x[0]*1000000000000000n,b=x[1];return(a/b+(a%b>0n?1n:0n)).toString()}
function meanCap(e,ds){return ds.reduce((m,v)=>min(m,D(S(e,v.L),v.s)),F(56))}
function ramp(E,R,ds,mode){
 let B=[ONE],base=[ONE],dec=[null],mean=meanCap(E,ds);assert(mean[0]>=0n,'infeasible energy');
 let deltas=Array.from({length:56},(_,a)=>ds.map(v=>({name:v.name,d:S(A(v.L,M(v.s,F(a+1))),E)})).reduce((x,y)=>C(x.d,y.d)>=0n?x:y));
 for(let b=1;b<=56;b++){let mk=min(ONE,D(mean,F(b))),v=mk,best=null;for(let a=0;a<b;a++){let delta=deltas[a];if(delta.d[0]<=0n)continue;let r=Math.max(0,a-2),f=D(F(R[b][a],(b-a)**2),M(F(2),delta.d)),w=M(f,mode==='single'?base[r]:B[r]);if(C(w,v)<0n){v=w;best={a,r,delta:str(delta.d),donor:delta.name,factor:str(f),R:str(F(R[b][a],(b-a)**2))}}}B.push(v);base.push(mk);dec.push(best)}
 return {B,dec};
}
function exactSolve(prior,thermal,pressure,composite,rankRows,env,strong){
 let cut=[16,24,32,40,48,56],times=['0','1/40','1/20','1/10','1/5','3/10','1/2','3/4','1','2','4'],ks=[12,16,20,24,28,32,36,40,44,48,52,56,64,72,80,96,112,128],DIM=F(rankRows.dim),ln=F('2103/50'),tails=new Map(ks.map(k=>[k,taylor(F(k))]));
 assert(C(taylor(ln),DIM)>0n);let rows=[],counts={strict:0,nonwins:0,recursive:0,strongEnvelope:0,rankGain:0,multiSlope:0};
 const same=(r,T)=>r.V===4&&C(F(r.T),T)===0n;
 for(let ts of times){let T=F(ts),p=prior.find(r=>same(r,T)),t=thermal.find(r=>r.d===2&&same(r,T)),pr=pressure.find(r=>r.d===2&&same(r,T)),f=composite.find(r=>r.d===2&&same(r,T));
  let FU=f?min(U,M(F(64),F(f.upper))):U,eU=A(FU,M(T,ln)),mean=meanCap(eU,donors),priorCandidates=[];
  if(p)for(let name of ['historical','joint_exact_dimension','matching'])priorCandidates.push({name:'matching_'+name,C:M(F(64),F(p[name].Cmax))});
  if(t)priorCandidates.push({name:'named_pressure',C:M(F(64),F(t.C[1]))});
  if(pr)for(let name of ['prior','old_composite','new'])if(pr[name]?.Cmax)priorCandidates.push({name:'pressure_'+name,C:M(F(64),F(pr[name].Cmax))});
  let priorMean=priorCandidates.length?priorCandidates.reduce((x,y)=>C(x.C,y.C)<=0n?x:y):null;
  let markMean=priorMean?min(mean,priorMean.C):mean,mark=cut.map(b=>min(ONE,D(markMean,F(b)))),abls=Object.fromEntries(['v2Simple','multiSimple','multiStrong','singleRank','recursiveRank'].map(key=>[key,mark.slice()])),choices=cut.map(()=>null);
  let grids=T[0]?ks:[0];for(let k of grids){let E=A(FU,M(T,F(k)));
   // Ecut below a true affine lower at C>=0 has no low-energy support; avoid infeasible mode.
   if(C(E,donors.reduce((a,b)=>max(a,b.L),Ldiag))<0n)continue;
   let R0=ramp(E,env.S,[donors[0]],'recursive'),R1=ramp(E,env.S,donors,'recursive'),R2=ramp(E,strong.P,donors,'recursive'),R3=ramp(E,strong.P,donors,'single'),
    tailFull=T[0]?min(ONE,D(DIM,tails.get(k))):ZERO;
   for(let [i,b] of cut.entries()){let rank=F(rankRows.rows[b].rank),tailRank=T[0]?min(ONE,D(rank,tails.get(k))):ZERO;
    for(let [key,rr,tail] of [['v2Simple',R0,tailFull],['multiSimple',R1,tailFull],['multiStrong',R2,tailFull],['singleRank',R3,tailRank],['recursiveRank',R2,tailRank]]){
      let v=min(ONE,A(rr.B[b],tail));if(C(v,abls[key][i])<0n){abls[key][i]=v;if(key==='recursiveRank')choices[i]={k,E:str(E),tail:str(tail),low:str(rr.B[b]),chain:rr.dec.slice(0,b+1)}}
    }
   }
  }
  let out=cut.map((b,i)=>{let v=abls.recursiveRank[i],st=C(v,mark[i])<0n,rec=C(v,abls.singleRank[i])<0n,envGain=C(abls.multiStrong[i],abls.multiSimple[i])<0n,rankGain=C(v,abls.multiStrong[i])<0n,multi=C(abls.multiSimple[i],abls.v2Simple[i])<0n;
    counts.strict+=+st;counts.nonwins+=+!st;counts.recursive+=+rec;counts.strongEnvelope+=+envGain;counts.rankGain+=+rankGain;counts.multiSlope+=+multi;
    return {b,rank:rankRows.rows[b].rank,mark15:ceil15(mark[i]),...Object.fromEntries(Object.entries(abls).map(([k,r])=>[k+'15',ceil15(r[i])])),strict:st,recursive:rec,envGain,rankGain,multi,choice:choices[i]};});
  rows.push({T:ts,FU:str(FU),mean:str(mean),prior:priorMean?{name:priorMean.name,C:str(priorMean.C)}:null,markMean:str(markMean),priorCandidates:priorCandidates.map(x=>({name:x.name,C:str(x.C)})),rows:out});
 }
 return{free:freeSpectrum(),donors:donors.map(x=>({name:x.name,L:str(x.L),s:str(x.s)})),U:str(U),lnDimUpper:str(ln),counts,rows};
}

function geometryControl(strong){
 let id=(x,y)=>((x+8)%8)+8*((y+8)%8),edges=[],neighbors=Array.from({length:64},()=>[]),key=(a,b)=>a<b?a+':'+b:b+':'+a;
 for(let y=0;y<8;y++)for(let x=0;x<8;x++)for(let [dx,dy] of [[1,0],[0,1]]){let a=id(x,y),b=id(x+dx,y+dy);edges.push([a,b]);neighbors[a].push(b);neighbors[b].push(a)}
 const keys=new Set(edges.map(e=>key(...e)));assert(keys.size===128&&neighbors.every(u=>new Set(u).size===4));
 // Each 4x4 tile translated cover consists of four tiles, each physical bond included12 times.
 const cover=new Map();for(let oy=0;oy<4;oy++)for(let ox=0;ox<4;ox++){
 let count=0,seen=new Set();for(let Y of [0,4])for(let X of [0,4])for(let y=0;y<4;y++)for(let x=0;x<4;x++){
  let a=id(ox+X+x,oy+Y+y);seen.add(a);for(let [dx,dy] of [[1,0],[0,1]])if(x+dx<4&&y+dy<4){
    let b=id(ox+X+x+dx,oy+Y+y+dy),k=key(a,b);assert(keys.has(k));cover.set(k,(cover.get(k)||0)+1);count++;
  }}
 assert(seen.size===64&&count===96);
 }
 assert(cover.size===128&&[...cover.values()].every(x=>x===12));
 // Four perfect matchings partition physical edges.
 let mcover=new Map();for(let d=0;d<2;d++)for(let p=0;p<2;p++){let seen=new Set();for(let y=0;y<8;y++)for(let x=0;x<8;x++)if((d===0?x:y)%2===p){
  let a=id(x,y),b=id(x+(d===0),y+(d===1)),k=key(a,b);assert(!seen.has(a)&&!seen.has(b)&&keys.has(k));seen.add(a);seen.add(b);mcover.set(k,(mcover.get(k)||0)+1)
 }assert(seen.size===64)}assert(mcover.size===128&&[...mcover.values()].every(x=>x===1));
 const C=o=>edges.reduce((s,[a,b])=>s+(o[a]&&o[b]?1:0),0),P=o=>o.reduce((a,b)=>a+Number(b),0);
 // Every maximal-width stripe listed once (two orientations × eight offsets).
 let stripe=[];for(let d=0;d<2;d++)for(let shift=0;shift<8;shift++){let o=Array.from({length:64},(_,i)=>(( (d?Math.floor(i/8):i%8)-shift+8)%8)<4?1:0);assert(P(o)===32&&C(o)===56);stripe.push(o.join(''))}assert(new Set(stripe).size===16);
 // All literal local two-endpoint occupation configurations, for every actual bond incl seams; exterior six distinct.
 let local=0,wrapBonds=0;
 for(let [u,v] of edges){let au=neighbors[u].filter(x=>x!==v),av=neighbors[v].filter(x=>x!==u),sites=[u,v,...au,...av];assert(new Set(sites).size===8);
  if(Math.abs(u%8-v%8)===7||Math.abs(Math.floor(u/8)-Math.floor(v/8))===7)wrapBonds++;
  // Only mixed endpoints; all 2^6 exterior patterns, both directions.
  for(let mode of [0,1])for(let mask=0;mask<64;mask++){
   let a=0,b=0;for(let j=0;j<3;j++){a+=(mask>>j)&1;b+=(mask>>(3+j))&1}
   let occU=mode,occV=1-mode,old=occU*a+occV*b,newer=(1-occU)*a+(1-occV)*b;
   let z=occU?b-a:a-b,degOcc=occU?a:b,degVacInternal=3-(occU?b:a);
   assert(newer-old===z&&z===3-degOcc-degVacInternal&&z>=-3&&z<=3);local++;
  }
 }
 // Physical full-rank deterministic masks: checkerboards, stripes, pseudorandom rank32, clustered trial patterns.
 let masks=[Array.from({length:64},(_,i)=>((i%8+Math.floor(i/8))%2)),...stripe.map(x=>[...x].map(Number))];
 masks.push(masks[0].map(x=>1-x));
 let seed=317107;for(let k=0;k<64;k++){let a=Array.from({length:64},(_,i)=>i);for(let i=63;i>0;i--){seed=(Math.imul(seed,1664525)+1013904223)>>>0;let j=seed%(i+1);[a[i],a[j]]=[a[j],a[i]]}let o=Array(64).fill(0);for(let i of a.slice(0,32))o[i]=1;masks.push(o)}
 let dir=0,signs={plus:0,minus:0},wrapSigns={plus:0,minus:0},checks=0,maxjump=0,jumpControl=false;
 function wedge(o,u,v){let l=Array.from({length:64},(_,i)=>i).filter(i=>o[i]),p=l.indexOf(u);assert(p>=0&&!l.includes(v));let s=p%2?-1:1;l.splice(p,1);let q=l.filter(i=>i<v).length;s*=q%2?-1:1;return -s}
 for(let o of masks){let c=C(o),mixed=0,non0=0,qsum=0,K=0,degree=neighbors.map((r,i)=>r.reduce((s,j)=>s+Number(o[i]===o[j]),0));assert(P(o)===32&&c<=56);
  let B=nonisolatedBoundary(c),Bside=[0,0],types=[];
  for(let [a,b] of edges)if(o[a]!==o[b]){
   let u=o[a]?a:b,v=o[a]?b:a,du=degree[u],dv=degree[v],delta=3-du-dv,oo=o.slice();oo[u]=0;oo[v]=1;assert(C(oo)-c===delta);
   let s=wedge(o,u,v);assert(s===wedge(oo,v,u));signs[s>0?'plus':'minus']++;if(Math.abs(u%8-v%8)===7||Math.abs(Math.floor(u/8)-Math.floor(v/8))===7)wrapSigns[s>0?'plus':'minus']++;
   mixed++;qsum+=[3,4,6,12][du]+[3,4,6,12][dv];non0+=Number(du>0)+Number(dv>0);Bside[0]+=Number(du>0);Bside[1]+=Number(dv>0);types.push(delta);dir++;maxjump=Math.max(maxjump,Math.abs(delta));if(c===0&&delta===3)jumpControl=true;
  }
  assert(mixed===128-2*c&&qsum<=768&&non0>=2*B&&Bside.every(x=>x>=B));
  for(let b of [4,8,16,24,32,40,48,56])for(let a of [0,1,Math.max(0,b-4),b-1])if(a<b){let phi=x=>Math.max(0,Math.min(b-a,x-a)),n=types.reduce((s,d)=>s+(phi(c+d)-phi(c))**2,0);assert(n<=strong.P[b][a]);checks++}
 }
 assert(jumpControl&&maxjump===3&&signs.plus>0&&signs.minus>0&&wrapBonds===16);
 return {N:64,bonds:128,wrapBonds,tileCovers:16,tileBondIncidence:12,matchings:4,localCases:local,rank32Masks:masks.length,directedHops:dir,signs,wrapSigns,rowChecks:checks,exactStripeMasks:stripe.length,maxjump,negativeLongJump:{Cfrom:0,Cto:3,a:2,b:3,lowRequired:0}};
}

function verify(I){
 let z=inflateBase64(I.compressedPrior),p=JSON.parse(z.text);assert(JSON.stringify(p.old)===JSON.stringify(I.priorOld.rows)&&z.bytes===151653&&z.adler===2768556360,'prior compressed source');
 let env=envelopes(),strong=strongEnvelopes(),rank=rankBounds(),strict=0,degreeOnly=0,total=0;
 for(let b=1;b<=56;b++)for(let a=0;a<b;a++){assert(strong.P[b][a]<=env.S[b][a]&&env.P[b][a]<=env.S[b][a]);total++;strict+=Number(strong.P[b][a]<env.S[b][a]);degreeOnly+=Number(env.P[b][a]<env.S[b][a])}
 assert(total===1596&&strict===1537&&degreeOnly===0);
 let geometry=geometryControl(strong),result=exactSolve(p.new,I.thermal,I.pressure,I.composite,rank,env,strong);
 return {priorInflate:{bytes:z.bytes,adler:z.adler,oldExact:true},geometry,rank,envelopes:{simple:env.S,degreeOnly:env.P,strong:strong.P,boundary:strong.G.map(x=>({C:x.C,E:x.E,B:x.B,vertices:x.vs.length})),counts:{total,strict,degreeOnly}},result};
}
if(typeof module!=='undefined')module.exports={verify};
if(typeof require!=='undefined'&&require.main===module){if(process.argv.length!==3)throw Error('usage: node verify.js inputs.json');console.log(JSON.stringify(verify(JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'))),null,2))}
