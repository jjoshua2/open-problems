
const assert=(x,m)=>{if(!x)throw Error(m||'assert')};
function build(tets,full=false){
 let n=1+Math.max(...tets.flat()),pow=Array.from({length:n},(_,i)=>3**i),all=3**n,ms=s=>pow.reduce((a,p)=>a+Math.floor(s/p)%3-1,0),
 states=Array.from({length:all},(_,i)=>i).filter(s=>full||ms(s)===0),d=states.length,ix=new Map(states.map((s,i)=>[s,i])),zero=()=>Array.from({length:d},()=>Array(d).fill(0)),
 H=zero(),As=[];
 function action(s,i,j){let a=Math.floor(s/pow[i])%3-1,b=Math.floor(s/pow[j])%3-1,out=[];if(a*b)out.push([s,a*b]);if(a<1&&b>-1)out.push([s+pow[i]-pow[j],1]);if(a>-1&&b<1)out.push([s-pow[i]+pow[j],1]);return out;}
 for(let tet of tets){
  let A=zero();
  for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){
   let u=tet[a],v=tet[b];for(let j=0;j<d;j++)for(let [s,c] of action(states[j],u,v))H[ix.get(s)][j]+=c;
   for(let c=b+1;c<4;c++){let w=tet[c];for(let j=0;j<d;j++){
     for(let [s,x] of action(states[j],v,w))for(let [r,y] of action(s,u,v))A[ix.get(r)][j]+=x*y;
     for(let [s,x] of action(states[j],u,v))for(let [r,y] of action(s,v,w))A[ix.get(r)][j]-=x*y;
   }}
  }
  As.push(A);
 }
 const Q=(signs,local=false)=>{let C=zero(),m=tets.length;
   if(local){for(let A of As)for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(A[k][i])for(let j=0;j<d;j++)if(A[k][j])C[i][j]+=m*A[k][i]*A[k][j];}
   else {let A=zero();for(let a=0;a<m;a++)for(let i=0;i<d;i++)for(let j=0;j<d;j++)A[i][j]+=signs[a]*As[a][i][j];for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(A[k][i])for(let j=0;j<d;j++)if(A[k][j])C[i][j]+=A[k][i]*A[k][j];}
   return C;
 };
 return {H,As,Q,n,d,states,pow,ms,zero,ix,hd:2*tets.length,sd:16*tets.length**2,all};
}

function localSupport(){
 let P=build([[0,1,2,3]],true),Q=P.Q([1]),d=P.d,zero=P.zero,I=zero();for(let i=0;i<d;i++)I[i][i]=1;
 function prod(A,B){let C=zero();for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(A[i][k])for(let j=0;j<d;j++)if(B[k][j])C[i][j]+=A[i][k]*B[k][j];return C}
 let G=prod(Q,Q).map((r,i)=>r.map((x,j)=>x-12*Q[i][j]+(i===j?16:0)));
 for(let c of [4,16,24])G=prod(G,Q.map((r,i)=>r.map((v,j)=>v-(i===j?c:0))));
 let S=G.map((r,i)=>r.map((v,j)=>v+(i===j?24576:0)));
 assert(S.every((r,i)=>r.every((v,j)=>Number.isSafeInteger(v)&&v===S[j][i])));
 let SS=prod(S,S);assert(S.every((r,i)=>r.every((v,j)=>SS[i][j]===24576*v)));assert(S.reduce((a,r,i)=>a+r[i],0)===46*24576);
 let annul=prod(S,Q);assert(Q.every((r,i)=>r.every((v,j)=>annul[i][j]===24576*v)));
 return {num:S,den:24576,Q,H:P.H};
}
function embeddedSupport(P,tets){
 let S=localSupport(),M=P.zero();
 for(let tet of tets)for(let j=0;j<P.d;j++){
  let s=P.states[j],q=tet.reduce((a,i,k)=>a+Math.floor(s/P.pow[i])%3*3**k,0);
  for(let i=0;i<81;i++)if(S.num[i][q]){let r=s+tet.reduce((a,v,k)=>a+(Math.floor(i/3**k)%3-Math.floor(q/3**k)%3)*P.pow[v],0);assert(P.ix.has(r));M[P.ix.get(r)][j]+=S.num[i][q]}
 }
 return {M,den:tets.length*S.den};
}

const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a},lcm=(a,b)=>a/gcd(a,b)*b;
const SCL=1000000n,U=-1526695408n;
const TETS1=[[0,1,2,3]],TETS2=[[0,1,2,3],[2,4,5,6]],PERM=[5,6,2,4,3,0,1];
const big=A=>A.map(r=>r.map(x=>{assert(Number.isSafeInteger(x));return BigInt(x)}));
function exactLocal(){
 let P=build(TETS1,true),H=big(P.H),Q=big(P.Q([1])),d=P.d,zero=()=>Array.from({length:d},()=>Array(d).fill(0n)),I=zero();for(let i=0;i<d;i++)I[i][i]=1n;
 const mul=(A,B)=>{let C=zero();for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(A[i][k])for(let j=0;j<d;j++)if(B[k][j])C[i][j]+=A[i][k]*B[k][j];return C};
 const shift=(A,t)=>A.map((r,i)=>r.map((x,j)=>x-(i===j?t:0n))),tr=A=>A.reduce((s,r,i)=>s+r[i],0n),eq=(A,B)=>A.every((r,i)=>r.every((v,j)=>v===B[i][j]));
 assert(eq(mul(H,Q),mul(Q,H)));
 let E=[-4n,-3n,-1n,2n,6n],R=[],sum=zero();
 for(let J=0;J<=4;J++){let Pj=I,den=1n;for(let k=0;k<5;k++)if(k!==J){Pj=mul(Pj,shift(H,E[k]));den*=E[J]-E[k]}
   assert(eq(mul(Pj,Pj),Pj.map(r=>r.map(v=>v*den))));assert(eq(mul(H,Pj),Pj.map(r=>r.map(v=>v*E[J]))));
   let poly=Q;if(J===1){let Q2=mul(Q,Q).map((r,i)=>r.map((x,j)=>x-12n*Q[i][j]+(i===j?16n:0n)));poly=mul(poly,Q2)}
   if(J===2){poly=mul(mul(poly,shift(Q,4n)),shift(Q,24n))}
   if(J===3)poly=mul(poly,shift(Q,16n));
   assert(eq(mul(Pj,poly),zero()),'joint annihilator');
   let moments=[tr(Pj),tr(mul(Pj,Q)),tr(mul(mul(Pj,Q),Q))].map(x=>{assert(x%den===0n);return (x/den).toString()});
   R.push({J,H:E[J].toString(),moments});
   // multiply by common exact denominator for completeness check
   let D=1n;for(let e of E)for(let f of E)if(e!==f)D=lcm(D,e>f?e-f:f-e);
   // completeness follows H characteristic verified below; alternatively sum rational via common product
 }
 let char=I;for(let e of E)char=mul(char,shift(H,e));assert(eq(char,zero()));
 let G=mul(Q,Q).map((r,i)=>r.map((x,j)=>x-12n*Q[i][j]+(i===j?16n:0n)));for(let c of [4n,16n,24n])G=mul(G,shift(Q,c));
 let S=G.map((r,i)=>r.map((v,j)=>v+(i===j?24576n:0n)));
 assert(eq(mul(S,S),S.map(r=>r.map(v=>24576n*v))));assert(eq(mul(S,Q),Q.map(r=>r.map(v=>24576n*v))));assert(tr(S)===46n*24576n);
 let legacy=localSupport();assert(eq(big(legacy.num),S));
 assert(R.map(r=>r.moments.join(',')).join(';')==='3,0,0;18,72,672;30,280,5920;21,224,3584;9,0,0','expected spectral moments');
 // Q=0 ranks per J from above annihilators and moments; include literal trace projectors.
 return {sectors:R,rank:46,zeroRank:35,positiveEigenvalues:['(6-2sqrt5)/16','(6+2sqrt5)/16','1/4','1','3/2'],positiveTotalRanks:[6,6,10,14,10],Qden:16,projectorDen:24576};
}
function exactReduce(M,P,perm){
 let {states,pow,ix,all,d}=P,q=perm?states.map(s=>ix.get(perm.reduce((a,j,i)=>a+Math.floor(s/pow[i])%3*pow[j],0))):states.map((_,i)=>i),f=states.map(s=>ix.get(all-1-s)),out=[];
 for(let i=0;i<d;i++){assert(q[q[i]]===i&&f[f[i]]===i&&q[f[i]]===f[q[i]]);for(let j=0;j<d;j++)assert(M[i][j]===M[q[i]][q[j]]&&M[i][j]===M[f[i]][f[j]],'commute')}
 for(let a of perm?[1,-1]:[1])for(let b of [1,-1]){
  let done=new Set(),orbs=[];
  for(let i=0;i<d;i++)if(!done.has(i)){
   let m=new Map();for(let [k,s] of [[i,1],[q[i],a],[f[i],b],[q[f[i]],a*b]]){m.set(k,(m.get(k)||0)+s);done.add(k)}
   let v=[...m].filter(x=>x[1]);if(v.length){let g=v.reduce((s,x)=>gcd(s,BigInt(x[1])),0n);v=v.map(([k,s])=>[k,BigInt(s)/g]);for(let [k,s] of v){assert(v.some(([j,t])=>j===q[k]&&t===BigInt(a)*s));assert(v.some(([j,t])=>j===f[k]&&t===BigInt(b)*s))}orbs.push(v)}
  }
  let A=orbs.map(u=>orbs.map(v=>u.reduce((s,[i,x])=>s+v.reduce((r,[j,y])=>r+x*y*M[i][j],0n),0n)));out.push({a,b,A});
 }
 assert(out.reduce((s,x)=>s+x.A.length,0)===d);return out;
}
function positive(A){
 let n=A.length,M=A.map(r=>r.slice()),p=1n,minDigits=9999,last=0n;
 for(let k=0;k<n;k++){let q=M[k][k];assert(q>0n,'nonpositive pivot '+k);minDigits=Math.min(minDigits,q.toString().length);last=q;
 for(let i=k+1;i<n;i++)for(let j=i;j<n;j++){let z=M[i][j]*q-M[i][k]*M[k][j];assert(z%p===0n,'Bareiss division');M[i][j]=M[j][i]=z/p}p=q;}
 return {n,minDigits,last:last.toString()};
}
function exactCheck(P,perm,Q,sden,mode,a,l){
 let H=big(P.H),D=lcm(lcm(BigInt(P.hd),BigInt(sden)),SCL),M=H.map((r,i)=>r.map((v,j)=>mode==='geo'?-Q[i][j]*(D/BigInt(sden))+(i===j?BigInt(l)*(D/SCL):0n):
  v*(D/BigInt(P.hd))+(mode==='local'?1n:-1n)*Q[i][j]*BigInt(a)*(D/BigInt(sden))-(i===j?BigInt(l)*(D/SCL):0n)));
 return exactReduce(M,P,perm).map(({a,b,A})=>({a,b,...positive(A)}));
}
function ray(Q,den){
 let d=Q.length,best=null;for(let seed=0;seed<8;seed++){
 let v=Array.from({length:d},(_,i)=>BigInt((i*101+seed*57+i*i*13+seed*i*7)%211-105));
 for(let u=0;u<80;u++){let w=Q.map(r=>r.reduce((s,x,j)=>x?s+x*v[j]:s,0n)),mx=w.reduce((a,b)=>a>(b<0n?-b:b)?a:(b<0n?-b:b),0n);assert(mx>0n);v=w.map(x=>x*SCL/mx)}
 let w=Q.map(r=>r.reduce((s,x,j)=>s+x*v[j],0n)),num=v.reduce((s,x,j)=>s+x*w[j],0n),dd=BigInt(den)*v.reduce((s,x)=>s+x*x,0n);if(!best||num*best.den>best.num*dd)best={num,den:dd,v,seed};
 }
 return {num:best.num.toString(),den:best.den.toString(),v:best.v.map(String),seed:best.seed,floor:(best.num*SCL/best.den).toString()};
}
const ceil=(a,b)=>a/b+(a%b>0n?1n:0n),floor=(a,b)=>a/b-(a%b<0n?1n:0n);
function replayExact(){
 let spectrum=exactLocal(),macro=[],locals=[];
 for(let [name,tets,perm,geol,l] of [['single',TETS1,null,1500001,-2154509],['pair',TETS2,PERM,1248117,-2019113]])for(let sg of name==='single'?[1]:[1,-1]){
 let P=build(tets),Q=big(P.Q(tets.map((_,i)=>i?sg:1))),r={name,sg,d:P.d,geometry:geol,geometryCheck:exactCheck(P,perm,Q,P.sd,'geo',0,geol),geometryRay:ray(Q,P.sd),energyCheck:exactCheck(P,perm,Q,P.sd,'macro',1,l),l,cap9:(U-BigInt(l)*1000n).toString()};assert(BigInt(r.cap9)<BigInt(r.geometryRay.floor)*1000n);macro.push(r)
 }
 let P=build(TETS2),S=embeddedSupport(P,TETS2);
 for(let [name,Q,den,a,l] of [['square',big(P.Q([1,1],true)),P.sd,300,-1514040],['support',big(S.M),S.den,44,-1513730]]){
 let r={name,a,l,cert:exactCheck(P,PERM,Q,den,'local',a,l),floor12:floor((BigInt(l)*1000n-U)*1000n,BigInt(a)).toString()};assert(BigInt(r.floor12)>0n);locals.push(r)
 }
 let negative=false,reason='';try{exactCheck(P,PERM,big(P.Q([1,1],true)),P.sd,'local',300,-1514000)}catch(e){negative=true;reason=e.message}assert(negative);
 return {spectrum,macro,locals,negative:{negative,reason}};
}

function frac(n,d=1n){assert(d!==0n);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]}
const addf=(a,b)=>frac(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mulf=(a,b)=>frac(a[0]*b[0],a[1]*b[1]),divf=(a,b)=>frac(a[0]*b[1],a[1]*b[0]),subf=(a,b)=>addf(a,[-b[0],b[1]]);
const fceil=(a,D)=>ceil(a[0]*D,a[1]),ffloor=(a,D)=>floor(a[0]*D,a[1]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
function expnegUpper(x){let term=[1n,1n],s=term;for(let i=1n;i<=80n;i++){term=divf(mulf(term,x),[i,1n]);s=addf(s,term)}return frac(s[1],s[0]);}
function logUpper(x){let k=0n;while(!lt(x,[2n,1n])){x=divf(x,[2n,1n]);k++}assert(!lt(x,[1n,1n]));
 function inner(z){let z2=mulf(z,z),p=z,s=[0n,1n];for(let i=0n;i<40n;i++){s=addf(s,divf(p,[2n*i+1n,1n]));p=mulf(p,z2)}let tail=divf(p,mulf([81n,1n],subf([1n,1n],z2)));return mulf([2n,1n],addf(s,tail))}
 return addf(inner(divf(subf(x,[1n,1n]),addf(x,[1n,1n]))),mulf([k,1n],inner([1n,3n])));
}

function thermal(R){
 const β=[3n,4n],b=[3n,8n],D=10n**20n,ex=x=>frac(fceil(expnegUpper(x),D),D);
 const u=[U,1000000000n],params=[];
 for(let z of [0,2,4,6,8]){
  let Z=[3n,1n];
  for(let [delta,r0,r1] of [[1,6,12],[3,10,20],[6,7,14],[10,9,0]]){
   let x=mulf(β,[BigInt(delta),1n]);Z=addf(Z,mulf([BigInt(r0),1n],ex(x)));
   if(r1)Z=addf(Z,mulf([BigInt(r1),1n],ex(addf(x,[BigInt(z),1n]))));
  }
  let a=divf(addf(mulf([4n,1n],β),logUpper(Z)),[4n,1n]),A6=fceil(a,1000000n);params.push({z,a12:fceil(a,1000000000000n).toString(),a6:A6.toString(),A:frac(A6,1000000n)})
 }
 let rows=[],sq=R.locals.find(r=>r.name==='square'),sup=R.locals.find(r=>r.name==='support');
 for(let T of [0,10,25,50,75,100,110,115,118,120,125,150,160,175,180,190,194,195,200,250,300,400,500,1000,2000,3000,4000,5000,6000,7000,8000,10000]){
   // units 1e-4; valid 1 - T*3/8 >0 for all.
   let t=[BigInt(T),10000n],f=subf([1n,1n],mulf(t,b));assert(f[0]>0n);
   let naive=addf(u,mulf(t,[11n,10n])),e=divf(addf(u,mulf(t,params[0].A)),f);if(lt(naive,e))e=naive;
   let macro=R.macro.map(x=>{let c=fceil(subf(e,[BigInt(x.l),SCL]),1000000000n),geo=BigInt(x.geometry)*1000n;return {name:x.name,sg:x.sg,cap9:(c<geo?c:geo).toString(),strictGeometry:c<BigInt(x.geometryRay.floor)*1000n}});
   let lo=(r,e)=>{let c=ffloor(divf(subf([BigInt(r.l),SCL],e),[BigInt(r.a),1n]),1000000000000n);return c>0n?c:0n};
   let values=params.map(p=>{
     let num=subf(subf(mulf(f,[BigInt(sup.l),SCL]),mulf(t,p.A)),u),den=addf(mulf(f,[44n,1n]),mulf(t,[BigInt(p.z),4n])),v=ffloor(divf(num,den),1000000000000n);if(v<0n)v=0n;
     // direct chi^2 cut uses entropy with support r<=p/(9/100).
     let n2=subf(subf(mulf(f,[BigInt(sq.l),SCL]),mulf(t,p.A)),u),d2=addf(mulf(f,[300n,1n]),mulf(t,[25n*BigInt(p.z),9n])),p12=ffloor(divf(n2,d2),1000000000000n);if(p12<0n)p12=0n;
     return {z:p.z,r12:v.toString(),p12:p12.toString()};
   });
   let bestR=values.reduce((a,x)=>BigInt(x.r12)>a?BigInt(x.r12):a,lo(sup,e)),bestP=values.reduce((a,x)=>BigInt(x.p12)>a?BigInt(x.p12):a,lo(sq,e));if(bestR*9n/100n>bestP)bestP=bestR*9n/100n;
   rows.push({T_1e4:T,eU12:fceil(e,1000000000000n).toString(),macro,pNaive12:lo(sq,naive).toString(),rNaive12:lo(sup,naive).toString(),pUncond12:lo(sq,e).toString(),rUncond12:lo(sup,e).toString(),conditional:values,bestR12:bestR.toString(),bestP12:bestP.toString()})
 }
 assert(lt(logUpper([3n,1n]),[11n,10n]));
 return {beta:β.map(String),params:params.map(({A,...x})=>x),rows};
}

function literalSpin1(){
 let pow=[1,3,9],get=(s,j)=>Math.floor(s/pow[j])%3-1,eps=[[0,1,2,1],[1,2,0,1],[2,0,1,1],[1,0,2,-1],[0,2,1,-1],[2,1,0,-1]];
 const dot=(s,i,j)=>{let a=get(s,i),b=get(s,j),out=[];if(a*b)out.push([s,a*b]);if(a<1&&b>-1)out.push([s+pow[i]-pow[j],1]);if(a>-1&&b<1)out.push([s-pow[i]+pow[j],1]);return out};
 const axis=(s,site,k)=>{let m=get(s,site);if(k===2)return [[s,m]];let out=[];if(m<1)out.push([s+pow[site],k===1?-1:1]);if(m>-1)out.push([s-pow[site],1]);return out};
 let entries=0;
 for(let j=0;j<27;j++){let C=Array(27).fill(0),Q=Array(27).fill(0);
 for(let [s,a] of dot(j,1,2))for(let [t,b] of dot(s,0,1))C[t]+=2*a*b;
 for(let [s,a] of dot(j,0,1))for(let [t,b] of dot(s,1,2))C[t]-=2*a*b;
 for(let [a,b,c,sg] of eps)for(let [s,x] of axis(j,0,a))for(let [t,y] of axis(s,1,b))for(let [u,z] of axis(t,2,c))Q[u]+=sg*x*y*z;
 assert(Q.every((x,i)=>x===C[i]),'literal spin1 chirality');entries+=27;
 }
 assert(57n*57n>5n*25n*25n);return {entries,normalization:'2chi/i=2[D01,D12]; two transverse spin1 entries multiply to 1/2',positiveMinimumRationalLower:'9/100'};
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
function geometryReplay(){let out=[];for(let L of [4,6,8,12,16])for(let [shape,cycles] of [[{name:'single',tets:TETS1},[0]],[{name:'pair',tets:TETS2},[0,1,2,3]]])out.push(geometry(L,shape,'',cycles));let negative=[];for(let [L,b] of [[2,''],[4,'missing'],[4,'orient']]){let ok=false;try{geometry(L,{name:'pair',tets:TETS2},b,[0,1,2,3])}catch(e){ok=true;negative.push({L,b,reason:e.message})}assert(ok)}return {out,negative}}
function finalReplay(){let R=replayExact();return{arithmetic:R,thermal:thermal(R),literal:literalSpin1(),geometry:geometryReplay()}}
console.log(JSON.stringify(finalReplay(),null,2));
