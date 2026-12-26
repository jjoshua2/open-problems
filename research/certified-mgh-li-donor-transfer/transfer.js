function transfer(oldLi,newLi,radial,R){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},P=s=>Q(...s.split("/").map(BigInt)),A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),sub=(a,b)=>A(a,[-b[0],b[1]]),S=a=>a.join("/");
let e0=Q(-9,8),donor=L=>M(Q(25),A(M(Q(2,5),e0),M(Q(3,5),M(Q(1,9),P(L))))),nn=M(Q(2,10n**12n),Q(10n**12n*P(R)[1]/P(R)[0]));
let old=donor(oldLi),nw=donor(newLi),calc=(e,h)=>A(A(M(Q(4,5),P(e)),M(Q(1,5),h)),nn),rows=[];for(let s of radial)for(let [k,h]of [["old",old],["new",nw]]){let total=calc(s.E,h);rows.push({scale:s.scale,Hdonor:k,aux:S(h),radial:s.E,nuclear:S(nn),total:S(total),site:S(M(total,Q(1,3))),numeric:Number(total[0])/Number(total[1])})}
let O=P(rows.find(r=>r.scale==="1"&&r.Hdonor==="old").total),N=P(rows.find(r=>r.scale==="5/8"&&r.Hdonor==="new").total),Ronly=P(rows.find(r=>r.scale==="5/8"&&r.Hdonor==="old").total),Donly=P(rows.find(r=>r.scale==="1"&&r.Hdonor==="new").total);
return{oldLi,newLi,e0:S(e0),HOld:S(old),HNew:S(nw),rows,donorGain:S(sub(N,Ronly)),radialGain:S(sub(N,Donly)),combinedGain:S(sub(N,O)),newTotal:S(N),newSite:S(M(N,Q(1,3)))}}
