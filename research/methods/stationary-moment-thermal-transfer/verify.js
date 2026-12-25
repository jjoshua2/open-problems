// Exact finite stationary/Gibbs macro spin-moment extension.
// Run with Node.js; all decisions use BigInt rational arithmetic.
function compute() {
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 const F=(x,y=1n)=>{x=BigInt(x);y=BigInt(y);if(y===0n)throw Error("zero denominator");if(y<0n){x=-x;y=-y}const g=gcd(x,y);return [x/g,y/g]};
 const parse=s=>{const [a,b="1"]=s.split("/");return F(a,b)};
 const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
 const sub=(a,b)=>add(a,[-b[0],b[1]]);
 const mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
 const div=(a,b)=>F(a[0]*b[1],a[1]*b[0]);
 const cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
 const min=(a,b)=>cmp(a,b)<0n?a:b, str=a=>a[1]===1n?String(a[0]):a.join("/");
 const yes=(v,msg)=>{if(!v)throw Error(msg)};
 // Independently audited source anchors: 54bd118700ca49c5bc03f6255e11372db1056ecf, original rows blob 8d24044add9a1d4fd8a500a76aba50aab17ee8d4.
 const data=[
 ["2/5","0","-676490113507/1000000000000","-68146144509619654956211387073418071/134905616589844125847490031682156160","162593033318566086734825556311856987226405083/337264041474610314618725079205390400000000000","486921041/1000000000"],
 ["9/10","11/20","-499018278541/1000000000000","-4933373387/9544287840","30250948855103745259/83512518600000000000","92924757/250000000"],
 ["1","13/20","-102231992549/200000000000","-4933373387/8589859056","49588683155622010859/150322533480000000000","68224321/200000000"]
 ];
 // ln2 < .7 follows e^.7 > 1+.7+.7^2/2+.7^3/6 >2.
 yes(cmp(add(add(F(1),F(7,10)),add(F(49,200),F(343,6000))),F(2))>0n,"entropy");
 const N=64n,Ccross=F(3,2),commhalf=div(mul(F(5),Ccross),F(N*N));
 const half=F(1,2),G=10n**9n;
 function root(a,rhs){
   const f=v=>mul(mul(v,v),sub(v,a));
   const okay=x=>cmp(f(F(x,G)),rhs)>=0n;
   let lo=0n,hi=G/2n;
   if(!okay(hi))return half;
   while(hi-lo>1n){let m=(lo+hi)/2n;if(okay(m))hi=m;else lo=m}
   yes(okay(hi)&&!okay(hi-1n),"adjacent root signs");
   yes(cmp(F(hi,G),a)>=0n,"monotone branch");
   return F(hi,G);
 }
 const rows=[];
 for(const [j,k,L,U,astr,groundRoot] of data){
   const d=sub(parse(j),parse(k)),kappa=mul(F(4),d);
   yes(cmp(d,F(0))>0n,"positive secant");
   const a=div(add(sub(parse(U),parse(L)),mul(F(3,2),d)),kappa);
   yes(cmp(a,parse(astr))===0n,"exact anchor a");
   for(const Ts of ["0","1/100","1/40","1/20","1/10","1/5"]){
     const T=parse(Ts),delta=mul(T,F(7,10));
     const rhs=div(add(commhalf,mul(delta,F(1,4))),kappa);
     const v=root(a,rhs),mean=min(half,add(a,div(delta,kappa)));
     if(Ts==="0")yes(cmp(v,parse(groundRoot))===0n,"old ground root reproduced");
     const moment=add(mul(v,v),div(mul(F(2),mean),F(N)));
     const naive=add(mul(half,mean),div(mul(F(2),mean),F(N)));
     const best=min(F(17,64),min(moment,naive));
     rows.push({J:j,T:Ts,delta_bound:str(delta),root:str(v),mean:str(mean),moment_bound:str(moment),mean_only:str(naive),best:str(best),strict_vs_universal:cmp(best,F(17,64))<0n});
   }
 }
 return rows;
}
if(typeof console!=="undefined")console.log(JSON.stringify(compute(),null,2));

