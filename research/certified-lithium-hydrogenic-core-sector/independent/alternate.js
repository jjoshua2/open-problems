function alternate(prior,frozen){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},P=s=>R(...String(s).split("/")),add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>R(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-a[1]*b[0],eq=(a,b)=>cmp(a,b)===0n,max=(a,b)=>cmp(a,b)>=0n?a:b,min=(a,b)=>cmp(a,b)<=0n?a:b,fmt=a=>a.join("/"),assert=(x,m)=>{if(!x)throw Error(m)},Z=R(0),O=R(1),S=10n**55n,D=10n**12n;
function fl(a,z=S){let n=a[0]*z,b=a[1];return R(n>=0n?n/b:-((-n+b-1n)/b),z)}const ce=(a,z=S)=>neg(fl(neg(a),z));
const fac=n=>{let f=1n;for(let j=2;j<=n;j++)f*=BigInt(j);return f},I=(n,c)=>R(fac(n),BigInt(c)**BigInt(n+1));
function inner(n,m){ // ∫ s^m exp(-2s) [∫_0^s r^n exp(-2r) dr] ds
let corr=Z;for(let k=0;k<=n;k++)corr=add(corr,mul(R(2n**BigInt(k),fac(k)),I(m+k,4)));return mul(I(n,2),sub(I(m,2),corr))}
let integral=mul(R(32,3),add(inner(2,3),mul(R(1,3),inner(4,1))));assert(eq(integral,R(35,48)),"distance integral");
let w=div(O,integral),A=R(27,8),U=P(prior.U),L=P(prior.L),gap=sub(R(-27,4),U),bare=div(gap,A),d=div(gap,sub(A,w)),C=add(O,d),q=div(sub(U,L),sub(R(-27,4),L));assert(eq(w,P(frozen.rankOneRepulsion))&&eq(bare,P(frozen.doubleCoreBare))&&eq(d,P(frozen.doubleCoreNew))&&eq(C,P(frozen.meanCoreOccupationLower))&&eq(ce(q,D),P(frozen.quartetAnyEnergyAtMostU))&&eq(fl(gap,D),P(frozen.quartetExclusionGapLower)),"core/sector exact");
// Negative exponential via halving and alternating interval, not author's positive reciprocal Taylor.
function expNeg(x){let m=0;while(cmp(x,O)>0n){x=div(x,R(2));m++}let t=O,s=O,lo,hi;for(let j=1;j<=60;j++){t=div(mul(t,x),R(j));s=j%2?sub(s,t):add(s,t);if(j===59)lo=fl(s);if(j===60)hi=ce(s)}for(let j=0;j<m;j++){lo=fl(pow(lo,2));hi=ce(pow(hi,2))}return[lo,hi]}
function isqrt(n){assert(n>=0n,"sqrt");if(!n)return 0n;let l=0n,r=1n;while(r*r<=n)r*=2n;while(r-l>1n){let m=(l+r)>>1n;if(m*m<=n)l=m;else r=m}return l}
const sqrtlo=a=>R(isqrt(a[0]*S*S/a[1]),S),sqrthi=a=>add(sqrtlo(a),R(1,S));
function event(d,b){if(cmp(add(d,b),O)<=0n)return Z;let overlap=sub(sqrtlo(mul(d,b)),sqrthi(mul(sub(O,d),sub(O,b))));return pow(max(Z,overlap),2)}
// direct check at endpoints using Cauchy decomposition; below lower limit overlap with D cannot reach sqrt(d).
let rows=[];for(let f of frozen.rows){let x=mul(R(6),P(f.radius)),own=sub(O,mul(expNeg(x)[1],add(add(O,x),div(pow(x,2),R(2))))),b=pow(own,2),old=event(bare,b),fresh=event(d,b);
assert(eq(fl(own,D),P(f.own1sProbabilityLower))&&eq(fl(d,D),P(f.quantumCoreDoubleLower))&&eq(fl(old,D),P(f.bareLiteralLower))&&eq(fl(fresh,D),P(f.literalOppositeSpinPresenceLower)),"row endpoint "+f.radius);
assert((cmp(fresh,old)>0n)===f.strictImprovement&&(cmp(fresh,Z)>0n)===f.positive&&(cmp(fresh,Z)>0n&&eq(old,Z))===f.rescue,"comparison");
if(cmp(fresh,Z)>0n){let z=P(f.literalOppositeSpinPresenceLower),overlapHi=add(sqrthi(mul(b,z)),sqrthi(mul(sub(O,b),sub(O,z))));assert(cmp(pow(overlapHi,2),d)<=0n,"direct Cauchy boundary "+f.radius)}
rows.push({radius:f.radius,p:fmt(fl(own,D)),bare:fmt(fl(old,D)),new:fmt(fl(fresh,D)),strict:f.strictImprovement,rescue:f.rescue});}
// literal core occupancy basis: up wedge2 in 3 modes, down single3, use first-mode creation annihilation as bit toggle with permutation sign, compare sum pair products.
let basis=[];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let k=0;k<3;k++)basis.push([i,j,k]);let occ=[];for(let [i,j,k]of basis){let c=Number(i===0)+Number(j===0)+Number(k===0),D=Number(k===0)*(Number(i===0)+Number(j===0));assert(c<=1+D&&D>=c-1&&D<=1,"Pauli");occ.push([i,j,k,c,D])}
// Separate region-angle controls: zero overlap lower at d+b=1; sharp feasible z=0 for d=b=.5 (orthogonal-angle boundary); b=1 implies z≥d, no false equality away.
assert(event(R(1,2),R(1,2))[0]===0n&&event(R(1,4),R(1,2))[0]===0n&&cmp(event(R(1,2),O),R(1,2))<=0n,"threshold controls");
return{productMeanDistance:fmt(integral),rankOneRepulsion:fmt(w),doubleCoreBare:fmt(bare),doubleCoreNew:fmt(d),meanCoreOccupationLower:fmt(C),quartetUpperRounded:fmt(ce(q,D)),quartetGapRounded:fmt(fl(gap,D)),rows,occupationBasis:occ,strict:rows.filter(r=>r.strict).length,nonwins:rows.filter(r=>!r.strict).length,rescue:rows.filter(r=>r.rescue).length};
}
if(typeof require!=="undefined"&&require.main===module){let f=require("fs");console.log(JSON.stringify(alternate(...process.argv.slice(2).map(p=>JSON.parse(f.readFileSync(p,"utf8")))),null,2))}
