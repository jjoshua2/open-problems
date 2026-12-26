function build(seed,links){
let n=seed.n,N=1<<n,q=Array(N).fill(0n),st=seed.states;for(let i=0;i<st.length;i++)q[st[i]]=BigInt(seed.q[i]);const pc=x=>{let c=0;while(x){x&=x-1;c++}return c};if(st.some(s=>pc(s)!==n/2||q[s]!==((n/2)%2?-1n:1n)*q[s^(N-1)]))throw Error("seed");
let norm=st.reduce((s,x)=>s+q[x]*q[x],0n);
let memo=new Map;function exp(ops){let flip=0,z=0,sign=1;for(let [i,k,adj=0] of ops){let b=1<<i;if(k!==0){z^=b;if(flip&b)sign=-sign}if(k===1){sign=-sign;if(adj)sign=-sign}if(k!==2)flip^=b}
let key=flip*N+z;if(!memo.has(key)){let a=0n;for(let s of st){let u=q[s^flip];if(u)a+=(pc(s&z)%2?-1n:1n)*q[s]*u}memo.set(key,a)}return BigInt(sign)*memo.get(key)}
let seam=[{a:[],b:[],sign:1}];for(let [a,b,w=1] of links)for(let k=0;k<3;k++)seam.push({a:[[+a,k]],b:[[+b,k]],sign:k===1?-w:w});
let hterms=seed.edges.flatMap(([i,j,w=1])=>[0,1,2].map(k=>({ops:[[i,k],[j,k]],sign:k===1?-w:w})));let local=hterms.reduce((s,t)=>s+BigInt(t.sign)*exp(t.ops),0n);
const m=seam.length,M=m*m,pairs=Array.from({length:M},(_,i)=>[Math.floor(i/m),i%m]),empty=()=>Array.from({length:M},()=>new Map),G=empty(),H=empty(),A=seam.slice(1).map(empty),B=seam.slice(1).map(empty),adj=x=>x.map(([i,k])=>[i,k,1]);
for(let i=0;i<M;i++)for(let j=0;j<M;j++){let [ib,ik]=pairs[i],[ob,ok]=pairs[j],ket=[...seam[ok].a,...seam[ik].b],bra=[...adj(seam[ib].b),...adj(seam[ob].a)];let g=exp([...ket,...bra]);if(g)G[i].set(j,g);let h=hterms.reduce((s,t)=>s+BigInt(t.sign)*exp([...ket,...t.ops,...bra]),0n);if(h)H[i].set(j,h);for(let t=1;t<m;t++){let a=exp([...ket,...seam[t].a,...bra]),b=exp([...ket,...seam[t].b,...bra]);if(a)A[t-1][i].set(j,a);if(b)B[t-1][i].set(j,b)}}
return {M,m,G,H,A,B,seam,pairs,norm,local}}
