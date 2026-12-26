function alternateScan(lines) {
 const g=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("den");if(b<0n){a=-a;b=-b}let z=g(a,b);return [a/z,b/z]},p=x=>{if(x.includes("/"))return f(...x.split("/"));let [a,b=""]=x.split(".");return f(a+b,10n**BigInt(b.length))};
 const plus=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],minus=(a,b)=>plus(a,neg(b)),times=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]*b[1]===b[0]*a[1],lt=(a,b)=>a[0]*b[1]<b[0]*a[1],z=f(0),one=f(1),s=a=>a.join("/");
 let rows=lines.map(l=>{let [id,L]=l.split(","),q=id.split("_"),t=q.includes("t12")?p(q.pop()):z;if(q.includes("t12"))q.pop();let U=p(q.pop()),rank=BigInt(q.pop()),boundary=q.pop(),N=BigInt(q.pop()),geom=q.join("_");return{id,L:p(L),U,t,rank,N,geom,boundary,key:[geom,N,boundary].join("_")};});
 let results=[],group=new Set(rows.map(x=>x.key)),rankGroup=new Set(rows.map(x=>x.key+"_"+x.rank));let tested=[0,0,0];
 for(let x of rows){
 let donors=[];
 for(let y of rows){if(y.id===x.id||y.key!==x.key)continue;
  if(y.rank===x.rank)donors.push({...y,method:"same"});
  if(x.rank+y.rank===x.N)donors.push({...y,t:neg(y.t),L:plus(y.L,times(y.U,f(y.N-2n*y.rank,y.N))),method:"both PH"});
  if(x.rank===y.rank&&2n*x.rank===x.N&&eq(y.t,z))donors.push({...y,U:neg(y.U),L:minus(y.L,times(y.U,f(1,2))),method:"down PH"});
 }
 // Shift all donor coordinates to target origin; solve exact integer affine barycentric simplex.
 const ds=donors.map(q=>({...q,A:minus(q.U,x.U),B:minus(q.t,x.t)}));
 let best=x.L,which=null;
 function accept(D,W){if(W.some(v=>lt(v,z)))return;let a=z,b=z,l=z,w=z;for(let j=0;j<D.length;j++){a=plus(a,times(D[j].A,W[j]));b=plus(b,times(D[j].B,W[j]));l=plus(l,times(D[j].L,W[j]));w=plus(w,W[j])}if(!eq(a,z)||!eq(b,z)||!eq(w,one))throw Error("bad convex");tested[D.length-1]++;if(lt(best,l)){best=l;which={ids:D.map(q=>q.id),methods:D.map(q=>q.method),weights:W.map(s)}}}
 for(let j=0;j<ds.length;j++){let a=ds[j];if(eq(a.A,z)&&eq(a.B,z))accept([a],[one]);
 for(let k=j+1;k<ds.length;k++){let b=ds[k],D=minus(a.A,b.A),E=minus(a.B,b.B);
  if(!eq(D,z)||!eq(E,z)){let w=eq(D,z)?div(neg(b.B),E):div(neg(b.A),D);if(eq(plus(times(a.A,w),times(b.A,minus(one,w))),z)&&eq(plus(times(a.B,w),times(b.B,minus(one,w))),z))accept([a,b],[w,minus(one,w)]);}
  for(let l=k+1;l<ds.length;l++){let c=ds[l],cross=(u,v)=>minus(times(u.A,v.B),times(v.A,u.B)),ab=cross(a,b),bc=cross(b,c),ca=cross(c,a),det=plus(plus(ab,bc),ca);if(!eq(det,z))accept([a,b,c],[div(bc,det),div(ca,det),div(ab,det)])}
 }}
 if(which)results.push({id:x.id,prior:s(x.L),new:s(best),gain:s(minus(best,x.L)),...which});
 }
 return {total:rows.length,groups:group.size,rankGroups:rankGroup.size,tested,results};
}