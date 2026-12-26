console.log(JSON.stringify((()=>{// exact 27-state (three projected sites) literal ordered CAR, nonadjacent bond 0–2.
const assert=(x,m)=>{if(!x)throw Error(m)};
function run(order){
 let basis=[];for(let x=0;x<64;x++)if([0,1,2].every(i=>order[i].reduce((s,j)=>s+((x>>j)&1),0)<2))basis.push(x);
 let n=basis.length;assert(n===27,'basis');const zm=()=>Array.from({length:n},()=>Array(n).fill(0)), add=(a,b)=>a.map((r,i)=>r.map((x,j)=>x+b[i][j])), sc=(a,k)=>a.map(r=>r.map(x=>x*k)),mul=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0))), adj=a=>a[0].map((_,i)=>a.map(r=>r[i])), eq=(a,b)=>a.every((r,i)=>r.every((x,j)=>x===b[i][j])), N=(a)=>eq(a,zm()), diag=f=>basis.map((x,i)=>basis.map((_,j)=>i===j?f(x):0)), I=diag(()=>1), comm=(a,b)=>add(mul(a,b),sc(mul(b,a),-1));
 let aa=order.map(os=>os.map(o=>{let A=zm();for(let j=0;j<n;j++){let x=basis[j];if((x>>o)&1){let y=x^(1<<o),i=basis.indexOf(y),p=(x&((1<<o)-1)).toString(2).replaceAll('0','').length;A[i][j]=(p%2?-1:1)}}return A}));
 let num=aa.map(as=>as.map(a=>mul(adj(a),a))), hole=num.map(ns=>add(I,sc(add(...ns),-1))), electron=hole.map(h=>add(I,sc(h,-1)));
 for(let i=0;i<3;i++)for(let s=0;s<2;s++)assert(eq(mul(aa[i][s],adj(aa[i][s])),hole[i]),'projected a a†');
 let i=0,j=2,bss=aa[0].map((a,s)=>{let p=mul(adj(a),aa[j][s]);return add(p,adj(p))}), B=add(...bss);
 let sp=aa.map(a=>mul(adj(a[0]),a[1])), Z=num.map(a=>add(a[0],sc(a[1],-1)));
 // 2 P_s = (n_i n_j - Z_i Z_j)/2 -(S+ S- + S- S+)
 let P2=add(sc(add(mul(electron[i],electron[j]),sc(mul(Z[i],Z[j]),-1)),.5),sc(add(mul(sp[i],adj(sp[j])),mul(adj(sp[i]),sp[j])),-1));
 assert(P2.every(r=>r.every(Number.isInteger)),'integer two-singlet');let E=add(mul(electron[i],hole[j]),mul(hole[i],electron[j]));
 assert(eq(mul(B,B),E)&&eq(mul(P2,P2),sc(P2,2))&&N(mul(B,P2)),'B² occupancy and projector');
 for(let s=0;s<2;s++){
 let ns=add(num[i][s],num[j][s]), h=add(hole[i],hole[j]);
 for(const k of [i,j]){let a=aa[k][s];assert(N(mul(adj(a),mul(B,a)))&&N(mul(a,mul(B,adj(a)))),'same-end insertion/removal hop zero');assert(N(mul(adj(a),mul(P2,a))),'exchange removal zero')}
 assert(eq(mul(ns,P2),P2)&&N(mul(h,P2)),'singlet species charge');
 assert(eq(mul(ns,B),bss[s])&&eq(mul(h,B),B),'hopping species and hole boundary');
 // B_s² equals its one-spin allowed projector ≤ nσ, and ±B_s ≤ projector since partial involution.
 let bs=bss[s], es=mul(bs,bs);assert(eq(mul(es,es),es)&&eq(mul(ns,es),es)&&eq(mul(bs,es),bs),'species partial involution');
 assert(es.every((r,k)=>r.every((x,l)=>k===l?(x===0||x===1):x===0)),'support diag');
 }
 // disjoint local spectator site CAR even hopping and exchange commutes with odd annihilator
 for(let a of aa[1])assert(N(comm(a,B))&&N(comm(a,P2)),'even disjoint CAR');
 // verify staggered commutator on literal pair with opposite signs: [A,[−B,A]]=4B for A=n_i−n_j
 let A=add(electron[i],sc(electron[j],-1));assert(eq(comm(A,comm(sc(B,-1),A)),sc(B,4)),'staggered fsum');
 let L=electron[i];assert(eq(comm(L,comm(sc(B,-1),L)),B),'local fsum');
 return {order,states:n,pass:true};
}
return [run([[0,1],[2,3],[4,5]]),run([[0,3],[1,4],[2,5]])];})()));
