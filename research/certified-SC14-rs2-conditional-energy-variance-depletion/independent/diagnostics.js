function auditDiag(row,diag){
const S=10n**24n,Q=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),sqrt=n=>{let lo=0n,hi=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m<=n)lo=m;else hi=m}return lo},loRoot=x=>sqrt(x*S),upRoot=x=>{let n=x*S,k=sqrt(n);return k*k===n?k:k+1n},L=-804006n*S/1000000n,U=-70446117124n*Q,h=BigInt(row.hLo),d=h-U,B=BigInt(row.B),Bg=BigInt(row.Bgeneric),Bo=BigInt(row.Bop),Bs=BigInt(row.Bsame),p0=9n*S/10n;
let checks=0;function eq(a,b,l){if(String(a)!==String(b))throw Error(l+" "+a+" "+b);checks++}function dep(d,B){let a=fl(d*d,S);return fl(a*S,a+B)}
eq(d,diag.delta,"ground delta");eq(dep(d,B),diag.dep,"ground");eq(dep(d,Bg),diag.depGeneric,"ground generic");eq(2n*dep(d,B),diag.mean,"mean");eq(2n*dep(d,Bg),diag.meanGeneric,"mean generic");eq(S-dep(d,B),diag.pHFcap,"pHF");
let rows=[];for(let [name,E]of [["target",-1198n*S/10000n],["nominal",-122155n*S/1000000n]])for(let [type,B0]of [["signed",B],["generic",Bg]]){let v=diag.rows[name][type],cap=BigInt(v.cap),d=h-E;
function excludes(p){let g=(h-L)*p+(L-E)*S;return g>0n&&g*g>4n*B0*S*p*(S-p)}
if(!excludes(cap)||excludes(cap-1n)||cap<=S/2n)throw Error("cap bracket");checks+=3;eq(S-cap,v.depletion,"dep");
let signal=fl((h-L)*p0,S)+L-E,x=fl(signal*S,2n*upRoot(p0))-ce(upRoot(Bs)*upRoot(S-p0),S);eq(x>0n?fl(x*x,Bo):0n,v.opEnergy,"opEnergy");eq(3n*d-upRoot(B0),v.sigmaMin90,"sigma90");
for(let sig of [0n,S/10n,S/4n]){let r=v.variance[String(sig)],a=upRoot(B0)+sig,b=ce(a*a,S),dp=dep(d,b),y=fl(d*loRoot(p0),S)-ce((sig+upRoot(Bs))*upRoot(S-p0),S);eq(dp,r.dep,"variance");eq(S-dp,r.cap,"variance cap");eq(y>0n?fl(y*y,Bo):0n,r.oppConditional,"variance op");eq(S-dp>=p0,r.conditionalFeasible,"feasible")}
rows.push({name,type,cap:String(cap),excludesAtCap:true,notAtPrev:true})}return{R:row.R,checks,rows}}
