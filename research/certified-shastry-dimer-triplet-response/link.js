function link(){
const n=16,mat=f=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(f(i,j)))),I=mat((i,j)=>i===j?1:0),add=(A,B)=>A.map((r,i)=>r.map((v,j)=>v+B[i][j])),sc=(A,k)=>A.map(r=>r.map(v=>v*BigInt(k))),sub=(A,B)=>add(A,sc(B,-1)),mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,v,k)=>s+v*B[k][j],0n))),com=(A,B)=>sub(mul(A,B),mul(B,A)),same=(A,B)=>A.every((r,i)=>r.every((v,j)=>v===B[i][j])),zero=sc(I,0),swap=(a,b)=>mat((i,j)=>i===(((j>>a&1)===(j>>b&1))?j:j^(1<<a)^(1<<b))?1:0),h=(a,b)=>sub(sc(swap(a,b),2),I),assert=(x,m)=>{if(!x)throw Error(m)};
let P2a=add(swap(0,1),I),P2b=add(swap(2,3),I),P2=add(P2a,P2b),pres=add(add(h(0,2),h(1,2)),add(h(0,3),h(1,3))),checks=[];
for(let k of [2,3]){let H8=sc(add(h(0,k),h(1,k)),2),X=sub(H8,pres),R=com(H8,P2);assert(same(com(pres,P2),zero)&&same(com(X,P2a),zero),"pres and source commute");assert(same(com(P2,com(H8,P2)),sc(X,-4)),"exact Fsum");assert(same(mul(mul(X,X),X),sc(X,32))&&X.some(r=>r.some(v=>v)),"cross norm");assert(same(mul(mul(R,R),R),sc(R,-128))&&same(com(P2a,R),zero),"current norm center");
let C=com(P2b,R);assert(same(mul(mul(C,C),C),sc(C,512))&&C.some(r=>r.some(v=>v)),"onsite comm norm");
let poly=mul(mul(H8,add(H8,sc(I,8))),sub(H8,sc(I,4)));assert(same(poly,zero),"link physical eigen -1,.5,0");
checks.push({target:k,hilbert:n,cross_norm_squared_scaled:32,current_norm_squared_scaled:128,onsite_norm_squared_scaled:512,link_scaled_spectrum:[-8,0,4]})}
return checks
}
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(link(),null,2))
