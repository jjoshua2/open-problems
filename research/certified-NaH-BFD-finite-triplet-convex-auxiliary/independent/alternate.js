function alternate(row){
let gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a},r=(a,b=1n)=>{let d=gcd(a,b);return[a/d,b/d]},p=s=>r(...s.split("/").map(BigInt)),a=(x,y)=>r(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),m=(x,y)=>r(x[0]*y[0],x[1]*y[1]),s=(x,y)=>a(x,[-y[0],y[1]]),eq=(x,y)=>x[0]*y[1]===x[1]*y[0],f=x=>x[0]>=0n?x[0]*T/x[1]:-((-x[0]*T+x[1]-1n)/x[1]),T=10n**12n,U=r(-745965543027n,T),target=a(U,r(5n,1000n));
if(row.w!=="1/2"||row.h!=="1/2"||row.Z!==2||row.N!==2||row.up!==1||row.core!==10||row.oldH!=="-4/1")throw Error("prior source");
let old=p(row.old),cur=p(row.new),R=p(row.R),nuc=r(R[1],R[0]),A=s(old,m(p(row.oldH),r(1n,2n))),LN=m(s(A,nuc),r(2n));if(!eq(a(A,m(p(row.newH),r(1n,2n))),cur))throw Error("prior lower");
let rows=[];for(let [kind,h]of [["global",p(row.newH)],["bareTriplet",r(-5n,2n)],["certifiedTriplet",r(-2184606847426n,T)]]){let L=a(A,m(h,r(1n,2n))),gain=s(L,cur),margin=s(L,U);rows.push({kind,h,L,tick:f(L),gain,gainTick:f(gain),margin,marginTick:f(margin),primary:s(L,target)[0]>=0n,secondary:s(gain,r(3n,10n))[0]>=0n})}
return JSON.parse(JSON.stringify({A,LN,nuc,rows},(_,v)=>typeof v==="bigint"?String(v):v))}

if(typeof require==='function'&&require.main===module){let x=JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'));console.log(JSON.stringify(alternate(Array.isArray(x)?x.find(y=>y.id==='Molecule/HNa-R3.56667_q0_s0_none_bfd'):x),null,2))}
