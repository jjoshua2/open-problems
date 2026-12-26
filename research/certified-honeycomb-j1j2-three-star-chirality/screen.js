
function patch(stars, weights, g){
 let n=Math.max(...stars.flat())+1,states=Array.from({length:1<<n},(_,i)=>i).filter(i=>i.toString(2).replace(/0/g,'').length===Math.floor(n/2)),d=states.length,ix=new Map(states.map((s,i)=>[s,i]));
 const zero=()=>Array.from({length:d},()=>Array(d).fill(0)),I=zero();for(let i=0;i<d;i++)I[i][i]=1;
 const add=(A,B,w=1)=>{for(let i=0;i<d;i++)for(let j=0;j<d;j++)A[i][j]+=w*B[i][j];return A},scale=(A,w)=>A.map(r=>r.map(x=>x*w)),prod=(A,B)=>{let M=zero();for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(A[i][k])for(let j=0;j<d;j++)M[i][j]+=A[i][k]*B[k][j];return M};
 const dot=(a,b)=>{let M=zero();for(let j=0;j<d;j++){let s=states[j],diff=((s>>a)^(s>>b))&1;M[j][j]+=diff?-1:1;if(diff)M[ix.get(s^(1<<a)^(1<<b))][j]+=2;}return M};
 const sw=(s,a,b)=>(((s>>a)^(s>>b))&1)?s^(1<<a)^(1<<b):s;
 const C=(a,b,c)=>{let M=zero();for(let j=0;j<d;j++){let s=states[j];M[ix.get(sw(sw(s,b,c),a,b))][j]++;M[ix.get(sw(sw(s,a,b),b,c))][j]--;}return M};
 const H=zero(), L=[], M=[];
 stars.forEach(([r,a,b,c],j)=>{
  for(let v of [a,b,c])add(H,dot(r,v),weights[j]/8);
  for(let [u,v] of [[a,b],[b,c],[c,a]])add(H,dot(u,v),weights[j]*g/4);
  L.push(C(a,b,c));M.push(add(add(C(r,a,b),C(r,b,c)),C(r,c,a)));
 });
 const channel=(kind,signs)=>{let A=zero();stars.forEach((_,j)=>{
   if(kind!==1)add(A,L[j],weights[j]*signs[j]*(kind===0?1/4:1/8));
   if(kind!==0)add(A,M[j],weights[j]*signs[j]*(kind===1?1/12:(kind===2?1/24:-1/24)));
 });return scale(prod(A,A),-1)};
 const minEig=(mat)=>{let lo=-128,hi=128;for(let q=0;q<35;q++){let m=(lo+hi)/2,L=zero(),ok=true;for(let i=0;i<d&&ok;i++)for(let j=0;j<=i;j++){let x=mat[i][j]-(i===j?m:0);for(let k=0;k<j;k++)x-=L[i][k]*L[j][k];if(i===j){if(x<=1e-12){ok=false;break}L[i][j]=Math.sqrt(x)}else L[i][j]=x/L[j][j];}if(ok)lo=m;else hi=m}return (lo+hi)/2;};
 return {n,d,H,channel,minEig,states,ix,zero,prod,scale,L,M,dot,C,add};
}
