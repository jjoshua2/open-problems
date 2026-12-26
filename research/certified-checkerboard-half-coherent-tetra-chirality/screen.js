
const assert=(x,m)=>{if(!x)throw Error(m||"assert")};
function patch(tets,w,signs,kind=0){
 const n=1+Math.max(...tets.flat()),states=Array.from({length:1<<n},(_,i)=>i).filter(s=>s.toString(2).replace(/0/g,"").length===Math.floor(n/2)),d=states.length,ix=new Map(states.map((s,i)=>[s,i]));
 const zero=()=>Array.from({length:d},()=>Array(d).fill(0));
 const H=zero(),A=zero();
 const sw=(s,a,b)=>(((s>>a)^(s>>b))&1)?s^(1<<a)^(1<<b):s;
 for(let j=0;j<tets.length;j++){
  let tet=tets[j];for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let k=0;k<d;k++){let s=states[k],v=tet[a],u=tet[b],diff=((s>>u)^(s>>v))&1;H[k][k]+=(diff?-1:1)*w[j]/8;if(diff)H[ix.get(sw(s,u,v))][k]+=w[j]/4}
  const triples=kind===0?[[0,1,2,1],[0,1,3,1],[0,2,3,1],[1,2,3,1]]:kind===1?[[0,1,2,1],[0,1,3,-1],[0,2,3,1],[1,2,3,-1]]:[[0,1,2,1],[0,1,3,1],[0,2,3,-1],[1,2,3,-1]];
  for(let [a,b,c,sg] of triples)for(let k=0;k<d;k++){let s=states[k],u=tet[a],v=tet[b],z=tet[c],coef=w[j]*signs[j]*sg/16;A[ix.get(sw(sw(s,v,z),u,v))][k]+=coef;A[ix.get(sw(sw(s,u,v),v,z))][k]-=coef}
 }
 const Q=zero();for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(A[k][i])for(let j=0;j<d;j++)Q[i][j]+=A[k][i]*A[k][j];
 const minEig=(M)=>{let lo=-32,hi=32;for(let t=0;t<32;t++){let m=(lo+hi)/2,L=zero(),ok=true;for(let i=0;i<d&&ok;i++)for(let j=0;j<=i;j++){let x=M[i][j]-(i===j?m:0);for(let k=0;k<j;k++)x-=L[i][k]*L[j][k];if(i===j){if(x<=1e-12){ok=false;break}L[i][j]=Math.sqrt(x)}else L[i][j]=x/L[j][j];}if(ok)lo=m;else hi=m}return (lo+hi)/2};
 return {n,d,H,Q,A,minEig,states};
}

function symmetryReduce(M,states,perm){
 const ix=new Map(states.map((s,i)=>[s,i])),n=perm.length,full=(1<<n)-1,d=states.length;
 const map=s=>perm.reduce((r,j,i)=>r|(((s>>i)&1)<<j),0);
 let q=states.map(s=>ix.get(map(s))),f=states.map(s=>ix.get(s^full));
 for(let i=0;i<d;i++)for(let j=0;j<d;j++){assert(Math.abs(M[i][j]-M[q[i]][q[j]])<1e-10,"spatial commute");assert(Math.abs(M[i][j]-M[f[i]][f[j]])<1e-10,"flip commute")}
 let out=[];for(let a of [1,-1])for(let b of [1,-1]){
 let done=new Set(),orbs=[];
 for(let i=0;i<d;i++)if(!done.has(i)){let m=new Map();for(let [k,s] of [[i,1],[q[i],a],[f[i],b],[q[f[i]],a*b]]){m.set(k,(m.get(k)||0)+s);done.add(k)}let v=[...m].filter(x=>x[1]);if(v.length){let norm=Math.sqrt(v.reduce((r,x)=>r+x[1]**2,0));orbs.push(v.map(([k,s])=>[k,s/norm]))}}
 out.push({a,b,orbs,M:orbs.map(u=>orbs.map(v=>u.reduce((sum,[i,x])=>sum+v.reduce((r,[j,y])=>r+x*y*M[i][j],0),0)))});
 }
 assert(out.reduce((r,x)=>r+x.M.length,0)===d);return out;
}
function eig(M){let n=M.length,lo=-100,hi=100;for(let it=0;it<30;it++){let e=(lo+hi)/2,L=Array.from({length:n},()=>Array(n).fill(0)),ok=true;for(let i=0;i<n&&ok;i++)for(let j=0;j<=i;j++){let z=M[i][j]-(i===j?e:0);for(let k=0;k<j;k++)z-=L[i][k]*L[j][k];if(i===j){if(z<=1e-10){ok=false;break}L[i][j]=Math.sqrt(z)}else L[i][j]=z/L[j][j]}if(ok)lo=e;else hi=e}return (lo+hi)/2}
