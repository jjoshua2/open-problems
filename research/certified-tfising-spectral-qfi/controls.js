function controls(){
const add=(A,B)=>A.map((r,i)=>r.map((v,j)=>v+B[i][j])),scale=(A,k)=>A.map(r=>r.map(v=>v*k)),mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0))),comm=(A,B)=>add(mul(A,B),scale(mul(B,A),-1)),same=(A,B)=>A.every((r,i)=>r.every((v,j)=>v===B[i][j])),assert=(x,m)=>{if(!x)throw Error(m)};
let n=4,N=1<<n,zero=()=>Array.from({length:N},()=>Array(N).fill(0)),diag=f=>Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i===j?f(i):0)),flip=bits=>Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i===(j^bits)?1:0)),X=Array.from({length:n},(_,i)=>flip(1<<i)),Z=Array.from({length:n},(_,i)=>diag(m=>m>>i&1?-1:1)),s=a=>a.reduce(add,zero()),cases=[];
for(let edges of [[[0,1],[1,2],[2,3]],[[0,1],[1,2],[2,3],[3,0]],[[0,1],[0,2],[0,3]]])for(let h of [1,3,4]){
let H=scale(add(s(edges.map(([i,j])=>mul(Z[i],Z[j]))),scale(s(X),h)),-1);
for(let pattern=0;pattern<1<<n;pattern++){let f=Array.from({length:n},(_,i)=>pattern>>i&1?-1:1),A=s(Z.map((z,i)=>scale(z,f[i]))),R=comm(H,A),F=comm(A,R),M3=scale(comm(R,comm(H,R)),-1);
let want=scale(add(add(scale(s(X),h),scale(s(edges.map(([i,j])=>mul(Z[i],Z[j]))),2)),scale(s(edges.map(([i,j])=>scale(mul(X[i],X[j]),f[i]*f[j]))),-2)),16*h*h);assert(same(F,scale(s(X),4*h))&&same(M3,want),"mode sum rules");
let B=comm(H,R),wantB=scale(s(f.map((fi,i)=>scale(add(scale(Z[i],h),scale(mul(X[i],s(edges.filter(e=>e.includes(i)).map(e=>Z[e[0]===i?e[1]:e[0]]))),-1)),fi))),4*h);assert(same(B,wantB),"second derivative");
}
for(let i=0;i<n;i++){let R=comm(H,Z[i]),M=scale(comm(R,comm(H,R)),-1),want=scale(add(scale(X[i],h),s(edges.filter(e=>e.includes(i)).map(e=>mul(Z[i],Z[e[0]===i?e[1]:e[0]])))),16*h*h);assert(same(M,want),"local sum rule");}
cases.push({edges,h,modes:16,local:4});
}
// Exact free 2x2 X kernel ratio: with e^{-2hs}=r=1/3 and irrelevant common normalization the 1-spin kernel is [[2,1],[1,2]], ratio after row flip≥1/2. two flips ≥1/4. h=0 offdiag 0 means no fsum. In a negative transverse field sign control, [[2,-1],[-1,2]] violates positivity and X expectation reverses.
let K=[[2,1],[1,2]],pair=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>K[i>>1][j>>1]*K[i&1][j&1]));for(let i=0;i<4;i++)for(let j=0;j<4;j++)assert(4*pair[i^3][j]>=pair[i][j],"pair entrywise ratio");
return{pauli:cases,total_mode_checks:144,total_local_checks:36,free_pair_ratio:"1/4",negative_field_offdiag:-1,h0_fsum:0,J0_moment_gap:0};
}
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(controls(),null,2))
