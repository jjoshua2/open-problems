console.log(JSON.stringify((()=>{const assert=(q,m)=>{if(!q)throw Error(m)};
function run(order){
 let n=1<<order.flat().length,states=Array.from({length:n},(_,i)=>i).filter(x=>order[0].reduce((s,j)=>s+((x>>j)&1),0)===1&&order[1].reduce((s,j)=>s+((x>>j)&1),0)===1);
 // build on full Fock then restrict fixed species
 const zm=k=>Array.from({length:k},()=>Array(k).fill(0n)),add=(a,b)=>a.map((r,i)=>r.map((x,j)=>x+b[i][j])),sc=(a,k)=>a.map(r=>r.map(x=>x*k)),mul=(a,b)=>{let c=zm(a.length);for(let i=0;i<a.length;i++)for(let k=0;k<a.length;k++)if(a[i][k])for(let j=0;j<a.length;j++)if(b[k][j])c[i][j]+=a[i][k]*b[k][j];return c},adj=a=>a[0].map((_,i)=>a.map(r=>r[i])),eq=(a,b)=>a.every((r,i)=>r.every((x,j)=>x===b[i][j]));
 function op(k){let a=zm(n);for(let j=0;j<n;j++)if((j>>k)&1){let p=(j&((1<<k)-1)).toString(2).replaceAll("0","").length;a[j^(1<<k)][j]=p%2?-1n:1n}return a}
 function star(s){let a=op(order[s][0]),B=zm(n);for(let j=1;j<order[s].length;j++){let b=op(order[s][j]),c=mul(adj(a),b);B=add(B,sc(add(c,adj(c)),BigInt(j)))}return states.map(i=>states.map(j=>B[i][j]))}
 let B=order.map((_,s)=>star(s)),k=states.length;
 for(let a of B)assert(eq(mul(mul(a,a),a),sc(a,5n)),'rank-one star cubic');
 assert(eq(mul(B[0],B[1]),mul(B[1],B[0])),'even disjoint commute');
 const bit=x=>(((x>>order[0][0])&1)<<1)|((x>>order[1][0])&1);
 let labels=states.map(bit),I=states.map((_,i)=>states.map((_,j)=>i===j?1n:0n)), words=[{word:[],parity:0,A:I}],checked=0;
 for(let d=0;d<=6;d++){let next=[];for(let {word,parity,A} of words){assert(A.every((r,i)=>r.every((z,j)=>!z||(labels[i]^labels[j])===parity)),'word block parity');checked++;
 for(let s=0;s<2;s++)next.push({word:[...word,s],parity:parity^(1<<(1-s)),A:mul(B[s],A)})}words=next}
 return{order,states:k,words:checked,starCubic:true}
}
function pt(){ // four one-dimensional charge labels with orthogonal bath charge complement, exact rational mixed controls
 const n=4, pairs=[];for(let mix of [0,1,2,3,4]){ // ρ=(mix|u><u|+(4-mix)I_diag)/16; diagonal 1/4, offdiag mix/16
  let R=Array.from({length:16},()=>Array(16).fill(0));for(let a=0;a<n;a++)for(let b=0;b<n;b++){let z=a===b?4:mix;R[b*n+a][a*n+b]=z}
  let seen=new Set,nneg=0,neg=0;for(let a=0;a<n;a++){assert(R[a*n+a][a*n+a]===4,'positive diag');seen.add(a*n+a)}
  for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){let i=a*n+b,j=b*n+a;assert(!seen.has(i)&&!seen.has(j)&&R[i][i]===0&&R[j][j]===0&&R[i][j]===mix&&R[j][i]===mix,'paired PT block');seen.add(i);seen.add(j);neg+=mix;if(mix)nneg++}
  assert(seen.size===16&&neg===6*mix,'PT trace negativity');pairs.push({mix,negNum16:neg,nneg});
 }
 return pairs
}
return {orders:[run([[0,2,4],[1,3,5]]),run([[0,1,2],[3,4,5]])],pt:pt()};
})()));
