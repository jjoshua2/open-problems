// Exact angular-momentum response-channel projection. Integer/doubled-spin units.
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a||1n}
function q(n,d=1n){if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const ge=(a,b)=>a[0]*b[1]>=b[0]*a[1],max0=a=>ge(a,q(0n))?a:q(0n);
function weights(s,m){ // twice S, twice M
 s=BigInt(s);m=BigInt(m);if(s<2n||abs(m)>s||(s-m)%2n)throw Error("requires S>=1 and allowed M");
 const L=s*(s+2n)+8n;
 const L2=L*L+8n*((s-m)*(s+m+2n)+(s+m)*(s-m+2n));
 const js=[s-2n,s,s+2n],lam=js.map(j=>j*(j+2n));
 const direct=lam.map((v,i)=>{let [a,b]=lam.filter((_,k)=>k!==i);return q(L2-(a+b)*L+a*b,(v-a)*(v-b))});
 const formula=[q(s*s-m*m,2n*s*(s+1n)),q(m*m,s*(s+2n)),q((s+2n)**2n-m*m,2n*(s+2n)*(s+1n))];
 if(!direct.every((v,i)=>eq(v,formula[i])))throw Error("CG projector mismatch");
 if(!eq(direct.reduce(add,q(0n)),q(1n))||direct.some(v=>!ge(v,q(0n))))throw Error("invalid weights");
 return {direct,formula}
}
function contrast(S,chi0,chiS){ // integer S, rational interval endpoints; spin-scalar H and q=0 vector O
 const s=BigInt(S);if(s<1n)throw Error("S>=1");
 if(!ge(chi0[1],chi0[0])||!ge(chiS[1],chiS[0])||!ge(chi0[0],q(0n))||!ge(chiS[0],q(0n)))throw Error("invalid intervals");
 const r=q(2n*s+1n,(s+1n)**2n);
 const same=max0(sub(chiS[0],mul(r,chi0[1])));
 const lower=max0(sub(chi0[0],div(chiS[1],r)));
 const fSame=chiS[1][0]>0n?div(same,chiS[1]):null;
 const fLower=chi0[1][0]>0n?div(lower,chi0[1]):null;
 return {r,same,lower,fSame,fLower};
}
const tick=x=>q(BigInt(x),10n**18n);
function tests(){
 let cases=0;
 for(let s=2;s<=80;s++)for(let m=-s;m<=s;m+=2){weights(s,m);cases++}
 const x=contrast(2,[tick("1100079646668359511"),tick("1100080324553016969")],[tick("691688749075497349"),tick("691688944922999815")]);
 if(!ge(x.same,tick("80533013212710144")))throw Error("ECH comparator");
 // exact rigid, same-spin and lower-spin synthetic responses.
 for(let s=1;s<=40;s++){let r=q(BigInt(2*s+1),BigInt((s+1)*(s+1)));for(let a=0;a<=5;a++)for(let b=0;b<=5;b++)for(let c=0;c<=5;c++){ // chi0 = S+1 part a + S-1 part b; chiS = r*a + same-S part c
  let z=q(BigInt(a+b)),w=add(mul(r,q(BigInt(a))),q(BigInt(c))),t=contrast(s,[z,z],[w,w]);
  if(!ge(q(BigInt(c)),t.same)||!ge(q(BigInt(b)),t.lower))throw Error("false channel floor");
 }}
 return {cases,synthetic:40*6**3,ECH:x};
}
return {weights,contrast,tests,q};