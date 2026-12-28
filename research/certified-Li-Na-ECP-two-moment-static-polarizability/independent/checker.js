function peer(q,res,Fbounds,aS,mode="best",loose=false){
const abs=x=>x<0n?-x:x,gcd=(x,y)=>{x=abs(x);y=abs(y);while(y)[x,y]=[y,x%y];return x},R=(x,y=1n)=>{x=BigInt(x);y=BigInt(y);if(y<0n){x=-x;y=-y}const g=gcd(x,y);return[x/g,y/g]},add=(x,y)=>R(x[0]*y[1]+x[1]*y[0],x[1]*y[1]),neg=x=>R(-x[0],x[1]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>R(x[0]*y[0],x[1]*y[1]),div=(x,y)=>R(x[0]*y[1],x[1]*y[0]),sq=x=>mul(x,x),cmp=(x,y)=>x[0]*y[1]-x[1]*y[0],min=(...a)=>a.reduce((x,y)=>cmp(x,y)<=0n?x:y),max=(...a)=>a.reduce((x,y)=>cmp(x,y)>=0n?x:y),T=10n**12n,S=10n**50n,U=4000n,Z=R(0),O=R(1);
const fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d),ticks=(l,h)=>[String(fl(l[0]*T,l[1])),String(ce(h[0]*T,h[1]))];
function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2)),b;while((b=(a+n/a)>>1n)<a)a=b;return a}
function root(x){let n=isqrt(x[0]*S*S/x[1]);return R(n*n*x[1]===x[0]*S*S?n:n+1n,S)}
// Positive series reciprocal (not alternating halving); 180 terms valid for all nonnegative x.
function expUp(x){let t=O,s=O;for(let k=1;k<=180;k++){t=div(mul(t,x),R(k));s=add(s,t)}return div(O,s)}
function C(n,k){let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
let grid=[];for(let x=0;x<=160000;){grid.push(BigInt(x));if(x===160000)break;x+=x<16000?5:x<32000?10:x<64000?40:160}
q=q.map(BigInt);if(q.length!==grid.length||q[0]||q.at(-1))throw Error("grid");
const total=(p,A)=>{let sum=0n;for(let j=0;j<q.length-1;j++){
const h=grid[j+1]-grid[j],x=grid[j]<A*U?grid[j]:A*U,y=grid[j+1]<A*U?grid[j+1]:A*U;
for(let i=0;i<=2;i++)for(let k=0;k<=p;k++){let den=BigInt(p+3)*C(p+2,i+k);let c=420n*C(2,i)*C(p,k);if(c%den)throw Error("den");sum+=h*(c/den)*q[j]**BigInt(2-i)*q[j+1]**BigInt(i)*x**BigInt(p-k)*y**BigInt(k)}
}return sum};
let N=total(0,16n)/140n;let d=R(res.d[0],T),eps=root(div(sq(d),R(2))),amp=R(res.amp[0],T),as=R(...aS),F=Fbounds.map(x=>R(x,T)),a=R(T,res.gU),b=R(T,res.gL),c=R(T,BigInt(res.P[1])-BigInt(res.E[0]));
if(cmp(a,c)<=0n||cmp(a,b)>0n||cmp(F[0],Z)<=0n)throw Error("pole");
return res.rows.map(rr=>{let A=BigInt(rr.A),raw=[total(2,A),total(4,A)],Q2=R(3n*raw[0],420n*U**2n*N),Q4=R(3n*raw[1],420n*U**4n*N),weightedErr=add(mul(R(2),mul(d,root(Q4))),sq(mul(R(A),d))),uniformErr=mul(R(A*A),eps),error=mode==="uniform"?uniformErr:mode==="weighted"?weightedErr:min(weightedErr,uniformErr);
const inv=div(O,mul(R(2),as)),baseTail=mul(sq(amp),mul(R(2),mul(sq(inv),add(R(A),inv)))),tail=loose?baseTail:mul(baseTail,expUp(mul(R(2n*(A-16n)),as)));
let ML=mul(R(2,3),max(Z,sub(Q2,error))),MU=mul(R(2,3),add(add(Q2,error),tail)),MUt=mul(R(2,3),add(add(Q2,error),baseTail)),[fL,fU]=rr.osc.map(x=>R(x,T));
let firstL=mul(fL,sq(a)),fCap=min(fU,F[1]),allU=mul(F[1],sq(b)),splitU=add(mul(sub(F[1],fCap),sq(c)),mul(fCap,sq(b))),momentU=mul(MU,b),jensen=div(sq(ML),F[1]),cap=min(fCap,div(MU,a)),dualU=min(add(mul(sub(F[1],cap),sq(c)),mul(cap,sq(b))),add(mul(MU,c),mul(cap,mul(b,sub(b,c)))));
if(cmp(F[1],fL)<=0n)throw Error("denom");let lambda=max(Z,min(c,div(sub(ML,mul(fL,a)),sub(F[1],fL)))),dualL=add(mul(fL,sq(a)),mul(lambda,sub(mul(R(2),sub(ML,mul(fL,a))),mul(lambda,sub(F[1],fL))))),L=max(firstL,jensen,dualL),H=min(splitU,momentU,dualU),width=sub(H,L),oldW=sub(splitU,firstL);
return {A:Number(A),raw:raw.map(String),N:String(N),Q2:Q2.map(String),Q4:Q4.map(String),weightedErr:ticks(weightedErr,weightedErr),uniformErr:ticks(uniformErr,uniformErr),tail:ticks(tail,tail),tailLoose:ticks(baseTail,baseTail),moment:ticks(ML,MU),momentLooseUpper:ticks(MUt,MUt)[1],first:ticks(firstL,mul(fU,sq(b))),allWeight:ticks(Z,allU),split:ticks(firstL,splitU),momentOnly:ticks(jensen,momentU),dual:ticks(dualL,dualU),combined:ticks(L,H),lambda:lambda.map(String),upperGain:ticks(div(sub(splitU,H),splitU),div(sub(splitU,H),splitU))[0],widthGain:ticks(div(sub(oldW,width),oldW),div(sub(oldW,width),oldW))[0],widthRatio:ticks(div(width,L),div(width,L))[1]};});
}
return peer;