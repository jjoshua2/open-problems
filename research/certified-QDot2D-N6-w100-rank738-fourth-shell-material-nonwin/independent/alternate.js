function audit(base,prior,ref){
const D=32768n,T=10n**12n,R=10n**112n,orb=[];
const fact=n=>{let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return x;},choose=(n,k)=>fact(n)/fact(k)/fact(n-k),df=n=>{let z=1n;for(let i=n;i>0;i-=2)z*=BigInt(i);return z;};
for(let n=0;n<=4;n++)for(let x=0;x<=n;x++)orb.push({x,y:n-x,n,N:2n**BigInt(n)*fact(x)*fact(n-x)});
const ff=(a,c)=>{let out=[];for(let t=0;t<=Math.min(a,c);t++){let m=a+c-2*t,v=2n**BigInt(t)*fact(t)*choose(a,t)*choose(c,t);out.push([m,v]);}return out;};
const polys=[];
for(let a=0;a<15;a++)for(let c=a;c<15;c++)polys.push({a,c,x:ff(orb[a].x,orb[c].x),y:ff(orb[a].y,orb[c].y)});
const pid=Array.from({length:15},()=>Array(15));
polys.forEach((p,i)=>{pid[p.a][p.c]=pid[p.c][p.a]=i;});
let integral=Array.from(polys,()=>Array(polys.length).fill(0n)),cells=0;
const angular=(m,n)=>{let p=m/2,q=n/2,s=p+q;return [df(2*s-1)*df(2*p-1)*df(2*q-1),2n**BigInt(s)*fact(s)];};
for(let a=0;a<polys.length;a++)for(let b=0;b<=a;b++){
  const p=polys[a],q=polys[b];let val=0n,rawN=0n,rawD=1n;
  for(let [i,u] of p.x)for(let [j,v]of q.x)for(let [k,w]of p.y)for(let [l,z]of q.y){
    if((i+j)%2||(k+l)%2)continue;
    const [num,den]=angular(i+j,k+l),sg=((i+j+k+l)/2+j+l)%2?-1n:1n;
    const n=u*v*w*z*num*sg;
    rawN=rawN*den+n*rawD;rawD*=den;
    // Keep rational small by exact gcd.
    let x=rawN<0n?-rawN:rawN,y=rawD;while(y){let z=x%y;x=y;y=z;}rawN/=x;rawD/=x;
  }
  if(rawN*D%rawD)throw Error("denominator incompatible");val=rawN*D/rawD;
  integral[a][b]=integral[b][a]=val;cells++;
}
function mk(q){return {q,mask:q.reduce((m,x)=>m+2**x,0),norm:q.reduce((s,i)=>s*orb[i%15].N,1n),one:q.reduce((s,i)=>s+100*(1+orb[i%15].n),0)}}
const old=base.states.map(s=>mk(s.q.map(x=>x>=10?x+5:x)));
if(old.length!==610||old.some((s,i)=>s.norm!==BigInt(base.states[i].norm)||s.one!==base.states[i].one))throw Error("base embedding");
const ints=(a,c,b,d)=>integral[pid[a%15][c%15]][pid[b%15][d%15]];
const spin=x=>x<15?0:1;
function anti(a,b,c,d){
  return (spin(a)===spin(c)&&spin(b)===spin(d)?ints(a,c,b,d):0n)-(spin(a)===spin(d)&&spin(b)===spin(c)?ints(a,d,b,c):0n)
}
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function cmp(A,B){
  const nb=pc(A.mask^B.mask)/2;if(nb>2)return 0n;
  let v=0n;
  // Alternate occupied-list pair signs: remove sorted pair from B; insertion into A is adjoint of pair annihilation on A. Compare identical four spectators.
  const ab=A.q.filter(z=>!(B.mask&(1<<z))),ba=B.q.filter(z=>!(A.mask&(1<<z))),com=A.q.filter(z=>B.mask&(1<<z));
  const pair=(a,b,c,d)=>{
    if(a>b)[a,b]=[b,a];if(c>d)[c,d]=[d,c];
    let sg=(A.q.indexOf(a)+A.q.indexOf(b)+B.q.indexOf(c)+B.q.indexOf(d))%2?-1n:1n;
    let prod=1n;
    for(let s of B.q)if(s!==c&&s!==d)prod*=orb[s%15].N;
    return sg*anti(a,b,c,d)*prod;
  };
  if(nb===2)return pair(ab[0],ab[1],ba[0],ba[1]);
  if(nb===1){for(let x of com)v+=pair(ab[0],x,ba[0],x);return v;}
  for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)v+=pair(A.q[i],A.q[j],B.q[i],B.q[j]);
  return v;
}
const all=[];for(let a=0;a<15;a++)for(let b=a+1;b<15;b++)for(let c=b+1;c<15;c++)all.push([a,b,c]);
const p=prior.q.map(BigInt),keep=p.map((x,i)=>x!==0n?i:-1).filter(i=>i>=0);
const Nold=p.reduce((s,x,i)=>s+x*x*old[i].norm,0n);
if(String(Nold)!==ref.Nold||keep.length!==160)throw Error("old norm");
const cand=[],counts={shell4:0,triple3:0};let count=0;
for(const a of all)for(const b of all){
  const prom=a.concat(b).filter(z=>z>=3).length;
  let tag=prom<=2&&Math.max(a[2],b[2])>=10?"shell4":prom===3&&Math.max(a[2],b[2])<10?"triple3":null;
  if(!tag)continue;
  const A=mk(a.concat(b.map(z=>z+15)));counts[tag]++;
  let v=0n;for(let j of keep){v+=cmp(A,old[j])*p[j];count++;}
  const hf=cmp(A,old[0]);cand.push({...A,tag,v,hf,den:A.norm*(BigInt(A.one)*T-1119978664725566n)});
}
if(cand.length!==ref.candidates.length||count!==619360)throw Error("candidate count");
let cc=0,nhf=0,nres=0;
for(let j=0;j<cand.length;j++){let c=cand[j],r=ref.candidates[j];if(c.mask!==r[0]||c.tag!==r[1]||String(c.norm)!==r[2]||c.one!==r[3]||String(c.v)!==r[4]||String(c.hf)!==r[5])throw Error("candidate mismatch "+j);if(c.tag==="triple3"){if(c.hf!==0n)nhf++;if(c.v!==0n)nres++;}cc++;}
let selections=["v","hf"].map(key=>cand.slice().sort((a,b)=>{let diff=b[key]**2n*a.den-a[key]**2n*b.den;return diff<0n?-1:diff>0n?1:a.mask-b.mask;}).slice(0,128));
for(let j=0;j<2;j++){if(selections[j].some((x,i)=>x.mask!==ref.selection[j][i]||x.mask!==ref.exactRanking[j][i]))throw Error("rank mismatch");}
let oldEntries=[];
for(let i=0;i<old.length;i++)for(let j=0;j<=i;j++){let v=cmp(old[i],old[j]);if(v!==0n||i===j)oldEntries.push([i,j,v]);}
if(oldEntries.length!==base.entries.length)throw Error("old matrix count");
for(let i=0;i<oldEntries.length;i++){let [a,b,v]=oldEntries[i],r=base.entries[i];if(a!==r[0]||b!==r[1]||v*BigInt(base.D)!==BigInt(r[2])*D)throw Error("old matrix mismatch");}
const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b),sq=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}};
function atanScaled(d,n){let lo=0n,hi=0n;for(let i=0;i<n;i++){let den=BigInt(2*i+1)*d**BigInt(2*i+1),num=i%2?-R:R;lo+=floor(num,den);hi+=ceil(num,den);}let rem=ceil(R,BigInt(2*n+1)*d**BigInt(2*n+1));return n%2?[lo-rem,hi]:[lo,hi+rem];}
// Different Machin-like identity: π = 48 atan(1/18)+32 atan(1/57)−20 atan(1/239).
const A=atanScaled(18n,65),B=atanScaled(57n,42),C=atanScaled(239n,33);
const pi=[48n*A[0]+32n*B[0]-20n*C[1],48n*A[1]+32n*B[1]-20n*C[0]];
// Exact tangent identity: arg((18+i)^12(57+i)^8(239−i)^5)=π/4 because real=imag>0, and the total arg is in (0,1), by atan x<x and atan x>x−x³/3.
let z=[1n,0n];for(const [d,i,n] of [[18n,1n,12],[57n,1n,8],[239n,-1n,5]])for(let l=0;l<n;l++)z=[z[0]*d-z[1]*i,z[0]*i+z[1]*d];if(z[0]!==z[1]||z[0]<=0n)throw Error("Machin identity");
const ks=[10n*sq(floor(pi[0]*R,2n)),10n*(sq(ceil(pi[1]*R,2n))+1n)];
function exact(states,entries,q){let n=0n,h=0n,v=0n;for(let i=0;i<states.length;i++){let w=q[i]**2n*states[i].norm;n+=w;h+=w*BigInt(states[i].one);}for(let [i,j,z]of entries)v+=BigInt(i===j?1:2)*q[i]*q[j]*z;if(n<=0n||v<=0n)throw Error("nonpositive form");let lo=floor((h*D*R+v*ks[0])*T,n*D*R),hi=ceil((h*D*R+v*ks[1])*T,n*D*R);return {N:String(n),H0:String(h),V:String(v),lo:String(lo),hi:String(hi)};}
const output=[];
for(let j=0;j<2;j++){const states=old.concat(selections[j]),entries=oldEntries.slice();for(let i=610;i<states.length;i++)for(let k=0;k<=i;k++){let v=cmp(states[i],states[k]);if(v!==0n||i===k)entries.push([i,k,v]);}
 if(entries.length!==ref.arms[j].rowCount)throw Error("new matrix count");
 const oldq=p.concat(Array(128).fill(0n)),seed=Array(738).fill(0n);seed[0]=1n;
 const exacts=[exact(states,entries,seed),exact(states,entries,oldq),exact(states,entries,ref.arms[j].fit.q.map(BigInt))];
 for(let i=0;i<3;i++)for(let k of ["N","H0","V","lo","hi"])if(exacts[i][k]!==ref.arms[j].checked[i][k])throw Error("ray mismatch "+j+" "+i+" "+k+" "+JSON.stringify(exacts[i]));
 const norm=states.map(x=>Number(x.norm)),one=states.map(x=>x.one),numeric=entries.map(([i,k,z])=>[i,k,Number(z)*10*Math.sqrt(Math.PI/2)/Number(D)/Math.sqrt(norm[i]*norm[k])]);
let radius=Float64Array.from(one);for(let [i,k,v]of numeric){radius[i]+=Math.abs(v);if(i!==k)radius[k]+=Math.abs(v);}const shift=Math.ceil(Math.max(...radius))+1;
let vec=Float64Array.from(states,(_,i)=>i<610?Number(p[i])*Math.sqrt(norm[i])/Math.sqrt(Number(Nold)):0);
function apply(v){let out=Float64Array.from(v,(x,i)=>x*one[i]);for(let [i,k,a]of numeric){out[i]+=a*v[k];if(i!==k)out[k]+=a*v[i];}return out;}
for(let t=0;t<1200;t++){let w=apply(vec);for(let i=0;i<738;i++)w[i]=shift*vec[i]-w[i];let sum=0;for(let x of w)sum+=x*x;let z=Math.sqrt(sum);for(let i=0;i<738;i++)vec[i]=w[i]/z;}
const qq=Array.from(vec,(x,i)=>Math.round(1e12*x/Math.sqrt(norm[i])));let qdiff=0,maxDelta=0;for(let i=0;i<738;i++){let d=Math.abs(qq[i]-ref.arms[j].fit.q[i]);if(d)qdiff++;maxDelta=Math.max(maxDelta,d);}
if(qdiff||shift!==ref.arms[j].fit.shift)throw Error("proposal replay");
output.push({rowCount:entries.length,exacts,numeric:{shift,qdiff,maxDelta,iterations:1200}});
}
let a=output[0].exacts[2],b=output[1].exacts[2],o=output[0].exacts[1],gain=(x,y)=>[String(BigInt(x.lo)-BigInt(y.hi)),String(BigInt(x.hi)-BigInt(y.lo))];
const gates={gainA:gain(o,a),gainB:gain(o,b),match:gain(b,a),nominalMissA:String(BigInt(a.hi)-111979n*T/100n),priorAccuracyMissA:String(BigInt(a.hi)-111989n*T/100n),allNonwin:BigInt(gain(o,a)[1])<T/10n&&BigInt(gain(o,b)[1])<T/10n&&BigInt(gain(b,a)[1])<T/40n&&BigInt(a.lo)>111979n*T/100n&&BigInt(b.lo)>111979n*T/100n};
for(let k of ["gainA","gainB","match","nominalMissA","priorAccuracyMissA"])if(JSON.stringify(gates[k])!==JSON.stringify(ref.gates[k]))throw Error("gate mismatch "+k);
return {D:String(D),cells,counts,scanned:count,candidateExactRows:cc,nonzeroTripleHF:nhf,nonzeroTripleCorrelated:nres,rankingMatched:256,overlap:selections[0].filter(c=>selections[1].some(d=>d.mask===c.mask)).length,allSelectedShell4:selections.every(s=>s.every(c=>c.tag==="shell4")),oldMatrixExact:oldEntries.length,pi:pi.map(String),factor:ks.map(String),rootScale:String(R),output,gates};
}