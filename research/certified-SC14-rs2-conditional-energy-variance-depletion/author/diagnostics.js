function diagnostics(r){
const S=10n**24n,T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),root=n=>{if(n<0n)throw Error("sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},sqrtL=x=>root(x*S),sqrtU=x=>{let n=x*S,z=root(n);return z*z===n?z:z+1n},mulL=(a,b)=>fl(a*b,S),mulU=(a,b)=>ce(a*b,S);
let h=BigInt(r.hLo),B=BigInt(r.B),Bg=BigInt(r.Bgeneric),Bo=BigInt(r.Bop),Bs=BigInt(r.Bsame),L=-804006n*S/1000000n,U=-70446117124n*10n**12n;
let delta=h-U,delta2=mulL(delta,delta),dep=fl(delta2*S,B+delta2),depG=fl(delta2*S,Bg+delta2);
function trial(E,B){let d=h-E;function test(p){let g=(h-L)*p+(L-E)*S;return g>0n&&g*g>4n*B*S*p*(S-p)}let lo=S/2n,hi=S;if(test(lo)||!test(hi))throw Error("bracket");while(hi-lo>1n){let m=(lo+hi)>>1n;if(test(m))hi=m;else lo=m} // p>=hi impossible, conservatively p<=hi
let rr={depletion:S-hi,cap:hi,variance:{}},p0=9n*S/10n;
for(let sigma of [0n,S/10n,S/4n]){let d2=mulL(d,d),v=sqrtU(B)+sigma,v2=mulU(v,v),dep=fl(d2*S,d2+v2),sigL=mulL(d,sqrtL(p0))-mulU(sigma+sqrtU(Bs),sqrtU(S-p0)),opp=sigL>0n?fl(sigL*sigL,Bo):0n;rr.variance[String(sigma)]={dep,cap:S-dep,oppConditional:opp,conditionalFeasible:S-dep>=p0};}
let g=fl((h-L)*p0,S)+L-E,signal=fl(g*S,2n*sqrtU(p0)),x=signal-mulU(sqrtU(Bs),sqrtU(S-p0));rr.opEnergy=x>0n?fl(x*x,Bo):0n;rr.sigmaMin90=3n*d-sqrtU(B);return rr}
let rows={};for(let [name,E] of [["target",-1198n*S/10000n],["nominal",-122155n*S/1000000n]])rows[name]={signed:trial(E,B),generic:trial(E,Bg)};
return JSON.parse(JSON.stringify({R:r.R,h,delta,dep,depGeneric:depG,mean:2n*dep,meanGeneric:2n*depG,pHFcap:S-dep,rows},(k,v)=>typeof v==="bigint"?String(v):v))}
return diagnostics;