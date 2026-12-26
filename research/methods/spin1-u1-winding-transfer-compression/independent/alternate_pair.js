function literal(qs,g,d,sg=-1,cycle=true){
let q=qs.map(BigInt),s=new Map([[0,1n]]);for(let i=0;i<g.n;i++){let B=new Map;for(let[k,v]of s)for(let j=0;j<81;j++)if(q[j])B.set(k+j*81**i,v*q[j]);s=B}
let groups=Array.from({length:cycle?g.n:g.n-1},(_,i)=>g.seams.map(([a,b])=>[4*i+a,4*((i+1)%g.n)+b])),edges=groups.flat().concat(Array.from({length:g.n},(_,i)=>g.inner.map(([a,b])=>[4*i+a,4*i+b])).flat()),add=(B,k,v)=>B.set(k,(B.get(k)||0n)+v);
function act(A,edges){let B=new Map;for(let[k,q]of A){let sum=0;for(let[a,b]of edges){let x=3**a,y=3**b,i=Math.floor(k/x)%3,j=Math.floor(k/y)%3;sum+=(i-1)*(j-1);if(i<2&&j>0)add(B,k+x-y,q);if(i>0&&j<2)add(B,k-x+y,q)}add(B,k,BigInt(sum)*q)}return B}
function gate(A,e){let B=act(A,e);for(let[k,v]of B)B.set(k,BigInt(sg)*v);for(let[k,v]of A)add(B,k,BigInt(d)*v);return new Map([...B].filter(([k,v])=>v!==0n))}
let A=groups.reduce(gate,s),B=groups.slice().reverse().reduce(gate,s);if(A.size!==B.size||[...A].some(([k,v])=>B.get(k)!==v))throw Error("order");let N=0n,E=0n,H=act(A,edges);for(let[k,v]of A){N+=v*v;E+=v*(H.get(k)||0n)}return{n:g.n,N:String(N),E:String(E),support:A.size,bonds:edges.length}}
