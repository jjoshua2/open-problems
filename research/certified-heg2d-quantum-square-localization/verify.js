function quantumRows(shapes,anchors){
const assert=(x,m)=>{if(!x)throw Error(m||"assert")},g=(a,b)=>b?g(b,a%b):a<0n?-a:a,rat=(n,d=1n)=>{if(d<0n){n=-n;d=-d}let k=g(n,d);return[n/k,d/k]},p=x=>{let s=String(x);if(s.includes("/"))return rat(...s.split("/").map(BigInt));let [a,b=""]=s.split(".");return rat(BigInt(a+b),10n**BigInt(b.length))},add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>rat(a[0]**BigInt(n),a[1]**BigInt(n)),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],min=(a,b)=>lt(a,b)?a:b,max=(a,b)=>lt(a,b)?b:a,eq=(a,b)=>!lt(a,b)&&!lt(b,a),str=a=>a.join("/"),z=p(0),one=p(1);
const floor=(n,d)=>n/d-(n%d<0n?1n:0n),ceil=(n,d)=>n/d+(n%d>0n?1n:0n);
function isqrt(n){assert(n>=0n);if(n<2n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
const Q=10n**50n,iv=a=>[floor(a[0]*Q,a[1]),ceil(a[0]*Q,a[1])],ia=(a,b)=>[a[0]+b[0],a[1]+b[1]],is=(a,b)=>[a[0]-b[1],a[1]-b[0]],im=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[floor(v[0],Q),ceil(v[3],Q)]},id=(a,b)=>{assert(b[0]>0n);let v=[floor(a[0]*Q,b[0]),floor(a[0]*Q,b[1]),floor(a[1]*Q,b[0]),floor(a[1]*Q,b[1])],w=[ceil(a[0]*Q,b[0]),ceil(a[0]*Q,b[1]),ceil(a[1]*Q,b[0]),ceil(a[1]*Q,b[1])];return[v.reduce((a,b)=>a<b?a:b),w.reduce((a,b)=>a>b?a:b)]};
const sqi=a=>[isqrt(a[0]*Q),isqrt(a[1]*Q)+1n];
function atanInv(n){let s=[0n,0n],x=iv(rat(1n,n));for(let j=0;j<60;j++){let term=iv(rat(1n,BigInt(2*j+1)*n**BigInt(2*j+1)));s=j%2?is(s,term):ia(s,term)}return [s[0],s[1]+ceil(Q,121n*n**121n)]}
let pi=is(im(iv(p(16)),atanInv(5n)),im(iv(p(4)),atanInv(239n))),ci=id(iv(one),sqi(pi));
function Hpoly(u){let r=Array(2*u.length).fill(z);for(let j=0;j<u.length;j++){let n=2*j+1,a=p(u[j]);for(let k=0;k<=n;k++){r[k]=add(r[k],a);a=mul(a,rat(-2n*BigInt(n-k),BigInt((k+1)*(k+1))))}}return r}
function Glo(H,s){let x=iv(s),y=im(x,x),term=x,er=[0n,0n],ex=iv(one),v=iv(one);for(let k=0;k<60;k++){let t=id(term,iv(p(2*k+1)));er=k%2?is(er,t):ia(er,t);term=id(im(term,y),iv(p(k+1)));v=id(im(v,y),iv(p(k+1)));ex=ia(ex,v)}let erHi=ia(er,id(term,iv(p(121))))[1],erfc=is(iv(one),im(im(iv(p(2)),ci),[erHi,erHi]));let next=id(im(v,y),iv(p(61))),tail=id(next,is(iv(one),id(y,iv(p(62))))),exLower=id(iv(one),ia(ex,tail))[0],exUpper=id(iv(one),ex)[1];let h=H.slice().reverse().reduce((a,v)=>ia(im(a,y),iv(v)),[0n,0n]);return rat(ia(erfc,im(im(x,h),[exLower,exUpper]))[0],Q)}
function bin(n,k){let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v}
function monotone(H,root){let d=H.length,R=Array.from({length:d+1},(_,j)=>sub(j<d?mul(H[j],rat(BigInt(2*j+1),2n)):z,j?H[j-1]:z));R[0]=sub(R[0],rat(ci[0],Q));let end=pow(p("1.905"),2);assert(lt(end,p(root)));let B=Array.from({length:d+1},(_,k)=>{let a=z;for(let j=0;j<=k;j++)a=add(a,mul(mul(R[j],pow(end,j)),rat(bin(k,j),bin(d,j))));return a});assert(B.every(v=>lt(v,z)),"Bernstein");return str(B.reduce(max,z===null?z:p(-1000)))}
const sqrtUp=x=>rat(isqrt(floor(x[0]*10n**24n,x[1]))+1n,10n**12n);
function W(R,d,mode){let t=div(d,mul(p(2),R));if(!lt(t,one))return z;let ch=mul(pow(R,2),sub(one,t));if(mode==="chord")return ch;let dx=div(sub(one,t),p(16)),v=z;for(let j=0;j<16;j++){let u=add(t,mul(rat(BigInt(2*j+1),2n),dx));v=add(v,sqrtUp(sub(one,pow(u,2))))}let a=div(mul(mul(mul(p(4),pow(R,2)),dx),v),rat(pi[0],Q));return min(ch,rat(ceil(a[0]*10n**20n,a[1]),10n**20n))}

let sHi=rat(sqi(pi)[1],Q),piLo=rat(pi[0],Q),piHi=rat(pi[1],Q),cs=[];
for(let {shape} of shapes){let H=Hpoly(shape.u),mon=monotone(H,shape.firstRootLo),G=Glo(H,sHi);assert(lt(z,G));let w=div(G,sHi);cs.push({shape:shape.name,C:p(shape.C),w,mon})}
const rd=(a,S=10n**12n)=>str(rat(ceil(a[0]*S,a[1]),S)),lower=(a,S=10n**12n)=>str(rat(floor(a[0]*S,a[1]),S)),clip=a=>min(one,max(z,a)),bis=(predicate,low=z,high=one)=>{assert(!predicate(low),"lower not feasible");if(!predicate(high))return[high,high];for(let j=0;j<64;j++){let m=div(add(low,high),p(2));if(predicate(m))high=m;else low=m}return[low,high]};
let results=[];for(let a of anchors){let N=Number(a.id.split("_")[1]),rs=p(a.rs),U=p(a.U),K=p(a.K),inN=rat(1n,BigInt(N)),ab=N===26?[5,-1]:N===37?[6,-1]:[7,-3];assert(ab[0]**2+ab[1]**2===N);let reps=[];for(let i=0;i*i<=N;i++)for(let j=0;j<=i;j++)if(i*i+j*j===N)reps.push([i,j]);assert(reps.length===1&&reps[0][0]===ab[0]&&reps[0][1]===-ab[1]);let k1=ab,k2=[-ab[1],ab[0]],cosets=new Set;for(let i=0;i<N;i++)for(let j=0;j<N;j++){let x=((i*k1[0]+j*k2[0])%N+N)%N,y=((i*k1[1]+j*k2[1])%N+N)%N;cosets.add(x+","+y)}assert(cosets.size===N);
let Qcaps=[],best=one,el=one;for(let c of cs){let B=add(c.C,U);assert(lt(z,B));let potentialOnly=clip(div(min(sub(B,div(K,rs)),sub(c.C,p(a.c))),mul(p(2),c.w)));let kineticOnly=bis(q=>eq(q,one)?true:lt(B,div(max(K,div(mul(piLo,pow(sub(q,inN),2)),mul(q,sub(one,q)))),rs)),inN,one)[1];
function viol(q){if(eq(q,one))return true;let kin=div(mul(piLo,pow(sub(q,inN),2)),mul(q,sub(one,q)));return lt(B,add(div(max(K,kin),rs),mul(mul(p(2),c.w),q)))}
let [lo,hi]=bis(viol,inN,one),cap=hi;Qcaps.push({shape:c.shape,B:str(B),potentialOnly:str(potentialOnly),kineticOnlyUpper12:rd(kineticOnly),lo:str(lo),hi:str(hi),cap12:rd(hi),w:str(c.w)});best=min(best,cap);el=min(el,potentialOnly)}
let eventQ=rat(ceil(best[0]*10n**18n,best[1]),10n**18n);
let events=[];for(let delta of [".05",".1",".15",".2"])for(let epsilon of ["0",".05",".1"]){let t=mul(mul(p(4),piHi),pow(p(delta),2)),cl=sub(add(sub(one,div(t,p(2))),div(pow(t,2),p(24))),div(pow(t,3),p(720)));assert(lt(z,cl));let amp=max(z,sub(mul(sub(one,p(epsilon)),cl),p(epsilon))),q0=rat(floor(pow(amp,2)[0]*10n**18n,pow(amp,2)[1]),10n**18n);if(eq(q0,z)){events.push({delta,epsilon,cap:"1/1"});continue}
let mark=clip(div(eventQ,q0)),classical=clip(div(el,q0)),bestP=mark,bestCond=mark,ev=[];
for(let c of cs){let B=add(c.C,U);function violation(x){let m=mul(x,q0);if(!lt(inN,m))return false;let den=sub(eventQ,mul(x,pow(q0,2)));if(!lt(z,den))return true;let k=div(mul(piLo,pow(sub(m,inN),2)),den);return lt(B,add(div(max(K,k),rs),mul(mul(p(2),c.w),m)))}
let [lo,hi]=bis(violation,z,mark);let condHi=hi,condLo=lo;
if(lt(eventQ,q0)){
 function conditionalViolation(x){let m=mul(x,q0);if(!lt(inN,m))return false;if(eq(x,one))return true;let den=sub(one,x),h=mul(x,pow(q0,2)),zeta=div(mul(p(2),sub(m,inN)),den),qstar=div(add(sub(mul(p(2),h),inN),mul(m,zeta)),add(one,zeta)),q=min(eventQ,max(m,qstar));let v=sub(sub(q,h),div(pow(sub(q,m),2),den));assert(lt(z,v),"conditional variance");let k=div(mul(piLo,pow(sub(q,inN),2)),v);return lt(B,add(div(max(K,k),rs),mul(mul(p(2),c.w),m)))}
 [condLo,condHi]=bis(conditionalViolation,z,mark);
}
ev.push({shape:c.shape,lo:str(lo),hi:str(hi),conditionalLo:str(condLo),conditionalHi:str(condHi)});bestP=min(bestP,hi);bestCond=min(bestCond,min(condHi,hi));}
events.push({delta,epsilon,q0Lo:str(q0),mark12:rd(mark),classical12:rd(classical),refined12:rd(bestP),conditional12:rd(bestCond),strict:lt(bestCond,classical),refinesMarkov:lt(bestCond,mark),conditionalGain:lt(bestCond,bestP),orientationUnion12:rd(clip(mul(p(2),bestCond))),ev});
}
results.push({id:a.id,N,rs:a.rs,k1,k2,cosets:cosets.size,representations:reps,U:a.U,K:a.K,Qcaps,bestQ12:rd(best),eventQUpper18:str(eventQ),electrostaticOnly12:rd(el),events});
}
return {pi:[str(piLo),str(piHi)],sHi:str(sHi),witnesses:cs.map(c=>({shape:c.shape,C:str(c.C),w:str(c.w),mon:c.mon})),results};
}
function controls(){
 const A=(x,m)=>{if(!x)throw Error(m||"assert")};let cases=0;
 const roots=[[1n,0n],[0n,1n],[-1n,0n],[0n,-1n]];
 for(let n=2;n<=6;n++)for(let x=0;x<4**n;x++){let z=Array.from({length:n},(_,i)=>roots[Math.floor(x/4**i)%4]),R=z.reduce((a,b)=>[a[0]+b[0],a[1]+b[1]],[0n,0n]),Q=R[0]*R[0]+R[1]*R[1],re=z.map(a=>a[0]*R[0]+a[1]*R[1]),im=z.map(a=>a[1]*R[0]-a[0]*R[1]);A(re.reduce((a,b)=>a+b,0n)===Q);A(re.every((a,i)=>a*a+im[i]*im[i]===Q));let Im=im.reduce((a,b)=>a+b*b,0n);A(BigInt(n)*Im<=BigInt(n*n)*Q-Q*Q,"norm");cases++;}
 // Exact conditional minimizer grid: derivative sign linear, min clamped qstar. Rational BigInt comparison.
 const g=(a,b)=>b?g(b,a%b):a<0n?-a:a,F=(a,b=1n)=>{let k=g(a,b);return[a/k,b/k]},p=s=>F(...s.split("/").map(BigInt)),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],max=(a,b)=>lt(a,b)?b:a,min=(a,b)=>lt(a,b)?a:b,sq=a=>mul(a,a),one=F(1n),two=F(2n);
 let checks=0,interior=0,left=0,right=0;
 for(let n of [26,37,58])for(let q0 of ["11/20","4/5","9/10","97/100"])for(let pp of ["1/10","1/4","1/2","7/10"])for(let cap of ["9/20","1/2","3/5","7/10","3/4"]){
 let a=F(1n,BigInt(n)),q=p(q0),P=p(pp),c=p(cap),m=mul(P,q);if(!lt(a,m)||lt(c,m)||!lt(c,q))continue;let h=mul(P,sq(q)),zeta=div(mul(two,sub(m,a)),sub(one,P)),qstar=div(add(sub(mul(two,h),a),mul(m,zeta)),add(one,zeta)),chosen=min(c,max(m,qstar));if(lt(qstar,m))left++;else if(lt(c,qstar))right++;else interior++;
 function ratio(x){let D=sub(sub(x,h),div(sq(sub(x,m)),sub(one,P)));A(D[0]>0n);return div(sq(sub(x,a)),D)}
 let val=ratio(chosen);for(let i=0;i<=100;i++){let x=add(m,mul(sub(c,m),F(BigInt(i),100n)));A(!lt(ratio(x),val),"minimum");checks++}
 }
 return {phaseWordControls:cases,conditionalGridChecks:checks,interior,left,right,N1:"Q=1 identically and divergence zero; no inference",zeroMode:"k=0 excluded"};
}
if(typeof module!=='undefined')module.exports={quantumRows,controls};
