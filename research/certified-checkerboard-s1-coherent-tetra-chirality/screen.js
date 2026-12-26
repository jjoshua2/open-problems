
const assert=(x,m)=>{if(!x)throw Error(m||'assert')};
function build(tets,full=false){
 let n=1+Math.max(...tets.flat()),pow=Array.from({length:n},(_,i)=>3**i),all=3**n,ms=s=>pow.reduce((a,p)=>a+Math.floor(s/p)%3-1,0),
 states=Array.from({length:all},(_,i)=>i).filter(s=>full||ms(s)===0),d=states.length,ix=new Map(states.map((s,i)=>[s,i])),zero=()=>Array.from({length:d},()=>Array(d).fill(0)),
 H=zero(),As=[];
 function action(s,i,j){let a=Math.floor(s/pow[i])%3-1,b=Math.floor(s/pow[j])%3-1,out=[];if(a*b)out.push([s,a*b]);if(a<1&&b>-1)out.push([s+pow[i]-pow[j],1]);if(a>-1&&b<1)out.push([s-pow[i]+pow[j],1]);return out;}
 for(let tet of tets){
  let A=zero();
  for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){
   let u=tet[a],v=tet[b];for(let j=0;j<d;j++)for(let [s,c] of action(states[j],u,v))H[ix.get(s)][j]+=c;
   for(let c=b+1;c<4;c++){let w=tet[c];for(let j=0;j<d;j++){
     for(let [s,x] of action(states[j],v,w))for(let [r,y] of action(s,u,v))A[ix.get(r)][j]+=x*y;
     for(let [s,x] of action(states[j],u,v))for(let [r,y] of action(s,v,w))A[ix.get(r)][j]-=x*y;
   }}
  }
  As.push(A);
 }
 const Q=(signs,local=false)=>{let C=zero(),m=tets.length;
   if(local){for(let A of As)for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(A[k][i])for(let j=0;j<d;j++)if(A[k][j])C[i][j]+=m*A[k][i]*A[k][j];}
   else {let A=zero();for(let a=0;a<m;a++)for(let i=0;i<d;i++)for(let j=0;j<d;j++)A[i][j]+=signs[a]*As[a][i][j];for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(A[k][i])for(let j=0;j<d;j++)if(A[k][j])C[i][j]+=A[k][i]*A[k][j];}
   return C;
 };
 return {H,As,Q,n,d,states,pow,ms,zero,ix,hd:2*tets.length,sd:16*tets.length**2,all};
}
function reduce(M,P,perm){
 let {states,pow,ix,all,n,d}=P,orbitPerm=perm?states.map(s=>ix.get(perm.reduce((a,j,i)=>a+Math.floor(s/pow[i])%3*pow[j],0))):states.map((_,i)=>i),flip=states.map(s=>ix.get(all-1-s)),out=[];
 for(let i=0;i<d;i++)for(let j=0;j<d;j++){assert(M[i][j]===M[orbitPerm[i]][orbitPerm[j]]);assert(M[i][j]===M[flip[i]][flip[j]])}
 for(let a of perm?[1,-1]:[1])for(let b of [1,-1]){
  let done=new Set(),orbs=[];
  for(let i=0;i<d;i++)if(!done.has(i)){let map=new Map();for(let [j,sg] of [[i,1],[orbitPerm[i],a],[flip[i],b],[orbitPerm[flip[i]],a*b]]){map.set(j,(map.get(j)||0)+sg);done.add(j)}let v=[...map].filter(x=>x[1]);if(v.length){let norm=Math.sqrt(v.reduce((s,[i,x])=>s+x*x,0));orbs.push(v.map(([i,x])=>[i,x/norm]))}}
  out.push({a,b,orbs,M:orbs.map(u=>orbs.map(v=>u.reduce((s,[i,x])=>s+v.reduce((r,[j,y])=>r+x*y*M[i][j],0),0)))});
 }
 assert(out.reduce((s,x)=>s+x.M.length,0)===d);return out;
}
function eig(M){let n=M.length,lo=-512,hi=512;for(let it=0;it<32;it++){let e=(lo+hi)/2,L=Array.from({length:n},()=>Array(n).fill(0)),ok=true;for(let i=0;i<n&&ok;i++)for(let j=0;j<=i;j++){let z=M[i][j]-(i===j?e:0);for(let k=0;k<j;k++)z-=L[i][k]*L[j][k];if(i===j){if(z<=1e-11){ok=false;break}L[i][j]=Math.sqrt(z)}else L[i][j]=z/L[j][j]}if(ok)lo=e;else hi=e}return (lo+hi)/2}

function localSupport(){
 let P=build([[0,1,2,3]],true),Q=P.Q([1]),d=P.d,zero=P.zero,I=zero();for(let i=0;i<d;i++)I[i][i]=1;
 function prod(A,B){let C=zero();for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(A[i][k])for(let j=0;j<d;j++)if(B[k][j])C[i][j]+=A[i][k]*B[k][j];return C}
 let G=prod(Q,Q).map((r,i)=>r.map((x,j)=>x-12*Q[i][j]+(i===j?16:0)));
 for(let c of [4,16,24])G=prod(G,Q.map((r,i)=>r.map((v,j)=>v-(i===j?c:0))));
 let S=G.map((r,i)=>r.map((v,j)=>v+(i===j?24576:0)));
 assert(S.every((r,i)=>r.every((v,j)=>Number.isSafeInteger(v)&&v===S[j][i])));
 let SS=prod(S,S);assert(S.every((r,i)=>r.every((v,j)=>SS[i][j]===24576*v)));assert(S.reduce((a,r,i)=>a+r[i],0)===46*24576);
 let annul=prod(S,Q);assert(Q.every((r,i)=>r.every((v,j)=>annul[i][j]===24576*v)));
 return {num:S,den:24576,Q,H:P.H};
}
function embeddedSupport(P,tets){
 let S=localSupport(),M=P.zero();
 for(let tet of tets)for(let j=0;j<P.d;j++){
  let s=P.states[j],q=tet.reduce((a,i,k)=>a+Math.floor(s/P.pow[i])%3*3**k,0);
  for(let i=0;i<81;i++)if(S.num[i][q]){let r=s+tet.reduce((a,v,k)=>a+(Math.floor(i/3**k)%3-Math.floor(q/3**k)%3)*P.pow[v],0);assert(P.ix.has(r));M[P.ix.get(r)][j]+=S.num[i][q]}
 }
 return {M,den:tets.length*S.den};
}
