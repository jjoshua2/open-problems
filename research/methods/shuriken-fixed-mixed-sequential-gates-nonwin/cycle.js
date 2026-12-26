function quad(seed,geom,L,mode,order){
let n=12,M=4096,st=seed.states,q=new Float64Array(M);st.forEach((s,i)=>q[s]=seed.q[i]);if(q.reduce((a,b)=>a+b*b,0)!==23249668320)throw Error('seed');let pc=new Uint8Array(M);for(let i=1;i<M;i++)pc[i]=pc[i>>1]+(i&1);
let I=[0,0,1],P=(a,k)=>[k===2?0:1<<a,k===0?0:1<<a,1],mul=(a,b)=>[a[0]^b[0],a[1]^b[1],a[2]*b[2]*((pc[a[1]&b[0]]&1)?-1:1)],tr=a=>[a[0],a[1],a[2]*((pc[a[0]&a[1]]&1)?-1:1)], cache=new Map;
function ex(w){let[x,z,s]=w;if((pc[x]|pc[z]|pc[x&z])&1)return 0n;let k=x*M+z;if(!cache.has(k)){let a=0;for(let t of st)a+=q[t]*q[t^x]*(pc[t&z]&1?-1:1);if(!Number.isSafeInteger(a))throw Error('local');cache.set(k,BigInt(a))}return BigInt(s)*cache.get(k)}

// Cycle 0--1--3--2--0, four gates. Each row outgoing or incoming labels follow literal orientation.
let gates=[{a:0,b:2,links:[[1,4],[2,4],[7,10],[8,10]],d:9},{a:1,b:3,links:[[1,4],[2,4],[7,10],[8,10]],d:9},{a:0,b:1,links:[[11,0],[11,1]],d:8},{a:2,b:3,links:[[11,0],[11,1]],d:8}];
if(order==='HV')gates.reverse();
for(let g of gates){let t=[{a:I,b:I,c:BigInt(g.d)}];for(let [a,b]of g.links)for(let k=0;k<3;k++)t.push({a:P(a,k),b:P(b,k),c:k===1?1n:-1n});g.lab=t.flatMap(x=>t.map(y=>({a:[tr(x.a),y.a],b:[tr(x.b),y.b],c:x.c*y.c})))}
let cyc=[0,1,3,2],adj=cyc.map((v,i)=>[cyc[(i+3)%4],cyc[(i+1)%4]].map(w=>gates.findIndex(g=>g.a===v&&g.b===w||g.a===w&&g.b===v))), loc=Array.from({length:4},()=>I),memo=new Map;
function mat(i,obs){let key=i+':'+obs.join();if(memo.has(key))return memo.get(key);let v=cyc[i],[l,r]=adj[i],L=gates[l].lab,R=gates[r].lab,out=Array.from({length:L.length},()=>[]);
for(let a=0;a<L.length;a++)for(let b=0;b<R.length;b++){let x=L[a][gates[l].a===v?'a':'b'],y=R[b][gates[r].a===v?'a':'b'];let bra=l<r?mul(x[0],y[0]):mul(y[0],x[0]),ket=l<r?mul(y[1],x[1]):mul(x[1],y[1]),z=ex(mul(mul(bra,obs),ket))*R[b].c;if(z)out[a].push([b,z])}memo.set(key,out);return out}
function mult(A,B,n){let C=A.map(()=>[]);for(let i=0;i<A.length;i++){let t=Array(n).fill(0n);for(let[k,a]of A[i])for(let[j,b]of B[k])t[j]+=a*b;for(let j=0;j<n;j++)if(t[j])C[i].push([j,t[j]])}return C}
function trace(A,B){let r=B.map(t=>new Map(t)),s=0n;for(let i=0;i<A.length;i++)for(let[j,v]of A[i])s+=v*(r[j].get(i)||0n);return s}
let pp=new Map;function calc(){let mats=cyc.map((v,i)=>mat(i,loc[v])),p=[0,2].map(i=>{let key=i+':'+loc[cyc[i]].join()+':'+loc[cyc[i+1]].join();if(!pp.has(key))pp.set(key,mult(mats[i],mats[i+1],mats[(i+2)%4].length));return pp.get(key)});return trace(p[0],p[1])}
let N=calc();if(N<=0n)throw Error('norm');let E=0n,parts={internal:0n,vertical:0n,horizontal:0n,reverse:0n};
function bond(A,a,B,b,type){let z=0n;for(let k=0;k<3;k++){loc[A]=P(a,k);loc[B]=P(b,k);if(A===B)loc[A]=mul(P(a,k),P(b,k));z+=BigInt(k===1?-1:1)*calc();loc[A]=loc[B]=I}parts[type]+=z;E+=z;}
for(let v=0;v<4;v++)for(let[a,b]of seed.edges)bond(v,a,v,b,'internal');
for(let[a,b]of [[0,2],[1,3]])for(let[x,y]of [[1,4],[2,4],[7,10],[8,10]])bond(a,x,b,y,'vertical');
for(let[a,b]of [[0,1],[2,3]])for(let[x,y]of [[11,0],[11,1]]){bond(a,x,b,y,'horizontal');if(L===4)bond(b,x,a,y,'reverse')}
return{L,mode,order,N:String(N),E:String(E),parts:Object.fromEntries(Object.entries(parts).map(([k,v])=>[k,String(v)])),siteUpper:String(E*10n**12n/(192n*N)),cache:cache.size}}
