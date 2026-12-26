function independent(seed,links,d,queries,ori){
let n=seed.n,N=1<<n,q=Array(N).fill(0n),st=seed.states;for(let i=0;i<st.length;i++)q[st[i]]=BigInt(seed.q[i]);const pc=x=>{let c=0;while(x){x&=x-1;c++}return c};if(st.some(s=>pc(s)!==n/2||q[s]!==((n/2)%2?-1n:1n)*q[s^(N-1)]))throw Error("seed");
let norm=st.reduce((s,x)=>s+q[x]*q[x],0n);
let memo=new Map;function exp(ops){let flip=0,z=0,sign=1;for(let [i,k,adj=0] of ops){let b=1<<i;if(k!==0){z^=b;if(flip&b)sign=-sign}if(k===1){sign=-sign;if(adj)sign=-sign}if(k!==2)flip^=b}
let key=flip*N+z;if(!memo.has(key)){let a=0n;for(let s of st){let u=q[s^flip];if(u)a+=(pc(s&z)%2?-1n:1n)*q[s]*u}memo.set(key,a)}return BigInt(sign)*memo.get(key)}
let seam=[{a:[],b:[],sign:1}];for(let [a,b,w=1] of links)for(let k=0;k<3;k++)seam.push({a:[[+a,k]],b:[[+b,k]],sign:k===1?-w:w});
let hterms=seed.edges.flatMap(([i,j,w=1])=>[0,1,2].map(k=>({ops:[[i,k],[j,k]],sign:k===1?-w:w})));let local=hterms.reduce((s,t)=>s+BigInt(t.sign)*exp(t.ops),0n);
const m=seam.length,M=m*m,pairs=Array.from({length:M},(_,i)=>[Math.floor(i/m),i%m]),empty=()=>Array.from({length:M},()=>new Map),G=empty(),H=empty(),A=seam.slice(1).map(empty),B=seam.slice(1).map(empty),adj=x=>x.map(([i,k])=>[i,k,1]);
for(let i=0;i<M;i++)for(let j=0;j<M;j++){let [ib,ik]=pairs[i],[ob,ok]=pairs[j],ket=[...seam[ok].a,...seam[ik].b],bra=[...adj(seam[ib].b),...adj(seam[ob].a)];let g=exp([...ket,...bra]);if(g)G[i].set(j,g);let h=hterms.reduce((s,t)=>s+BigInt(t.sign)*exp([...ket,...t.ops,...bra]),0n);if(h)H[i].set(j,h);for(let t=1;t<m;t++){let a=exp([...ket,...seam[t].a,...bra]),b=exp([...ket,...seam[t].b,...bra]);if(a)A[t-1][i].set(j,a);if(b)B[t-1][i].set(j,b)}}
function mul(X,Y){let Z=empty();for(let i=0;i<M;i++){let row=Z[i];for(let[k,x]of X[i])for(let[j,y]of Y[k])row.set(j,(row.get(j)||0n)+x*y);for(let [j,v]of row)if(!v)row.delete(j)}return Z}
const tr=X=>X.reduce((s,r,i)=>s+(r.get(i)||0n),0n),id=()=>Array.from({length:M},(_,i)=>new Map([[i,1n]])),power=(X,k)=>{let Y=id();for(let i=0;i<k;i++)Y=mul(Y,X);return Y},trace2=(X,Y)=>X.reduce((s,r,i)=>s+[...r].reduce((a,[j,x])=>a+x*(Y[j].get(i)||0n),0n),0n);
function weights(d){let c=seam.map((s,i)=>i?-BigInt(s.sign):BigInt(d));return pairs.map(([a,b])=>c[a]*c[b])}
function weighted(X,w){return X.map((r,i)=>new Map([...r].filter(([j,x])=>w[i]&&x).map(([j,x])=>[j,x*w[i]])))}
let w=weights(d),w0=pairs.map(([a,b])=>a===0&&b===0?1n:0n),T=weighted(G,w),T0=weighted(G,w0);
let phase=pairs.map(([a,b])=>{let z=0;for(let j of [a,b])if(j){let k=seam[j].a[0][1];z^=(k!==2?2:0)^(k!==0?1:0)}return z});
let traceS=(X,Y,s)=>X.reduce((v,r,i)=>v+(s===null||phase[i]===s?[...r].reduce((a,[j,x])=>a+x*(Y[j].get(i)||0n),0n):0n),0n);
let rows=[];for(let {nt,cycle,sector=null} of queries){let Nf,Ei,Ec;if(nt===1){Nf=norm;Ei=local;Ec=0n}else if(cycle){let P=power(T,nt-2),Q=mul(P,T);Nf=traceS(T,Q,sector);Ei=BigInt(nt)*traceS(weighted(H,w),Q,sector);Ec=0n;for(let t=0;t<A.length;t++)Ec+=BigInt(nt)*BigInt(seam[t+1].sign)*traceS(weighted(A[t],w),mul(weighted(B[t],w),P),sector)}
else{let vals=Array.from({length:nt},(_,i)=>i===0?w0:w),seq=vals.map(v=>weighted(G,v)),element=X=>{let v=new Map([[0,1n]]);for(let A of X){let u=new Map;for(let [i,x] of v)for(let [j,y]of A[i])u.set(j,(u.get(j)||0n)+x*y);for(let [j,z]of u)if(!z)u.delete(j);v=u}return v.get(0)||0n};Nf=element(seq);Ei=0n;Ec=0n;for(let i=0;i<nt;i++){let f=seq.slice();f[i]=weighted(H,vals[i]);Ei+=element(f)}for(let i=0;i<nt-1;i++){for(let t=0;t<A.length;t++){let f=seq.slice();f[i]=weighted(A[t],vals[i]);f[i+1]=weighted(B[t],vals[i+1]);Ec+=BigInt(seam[t+1].sign)*element(f)}}}
rows.push({n:nt,cycle,sector,N:String(Nf),E:String(Ei+Ec),internal:String(Ei),cross:String(Ec)})}
return{ori,norm:String(norm),local:String(local),rows,cache:memo.size,nz:G.reduce((s,x)=>s+x.size,0)}
}